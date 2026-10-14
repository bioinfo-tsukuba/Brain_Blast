"""Gemma inference via vLLM, robust JSON parsing, and a resumable JSONL cache."""

import json
import os
import re
import sys
from pathlib import Path

import pandas as pd
from tqdm import tqdm

from .data import KEY
from .prompt import format_metadata, prompt_id, render

RETRY_SUFFIX = "\n\nYour answer must be ONLY one valid JSON object with the requested keys. No other text."

BOOL_KEYS = ["assay_10x_sc_or_sn", "target_anatomy", "wt_or_ad_sample"]

RESULT_COLS = [
    "pred_label_raw",
    "confidence_raw",
    *BOOL_KEYS,
    "failure_reasons",
    "parse_error",
    "raw_output",
]


class GemmaVLLM:
    def __init__(
        self,
        model: str,
        max_model_len: int = 16384,
        gpu_memory_utilization: float = 0.90,
        max_new_tokens: int = 256,
        seed: int = 42,
        kv_cache_dtype: str = "auto",
    ):
        os.environ.setdefault("CUDA_DEVICE_ORDER", "PCI_BUS_ID")
        # Greedy decoding needs no FlashInfer top-k/top-p kernel; skipping it avoids a JIT build.
        os.environ.setdefault("VLLM_USE_FLASHINFER_SAMPLER", "0")
        # JIT builds (ninja) must be found even when the conda env is not activated.
        env_bin = os.path.dirname(sys.executable)
        if env_bin not in os.environ.get("PATH", "").split(os.pathsep):
            os.environ["PATH"] = env_bin + os.pathsep + os.environ.get("PATH", "")
        from vllm import LLM, SamplingParams

        self.model = model
        self.max_model_len = max_model_len
        self.max_new_tokens = max_new_tokens
        self.gpu_memory_utilization = gpu_memory_utilization
        self.kv_cache_dtype = kv_cache_dtype
        self.llm = LLM(
            model=model,
            max_model_len=max_model_len,
            gpu_memory_utilization=gpu_memory_utilization,
            enable_prefix_caching=True,
            kv_cache_dtype=kv_cache_dtype,
            limit_mm_per_prompt={"image": 0, "audio": 0},
            seed=seed,
        )
        self.tokenizer = self.llm.get_tokenizer()
        self.sampling = SamplingParams(temperature=0.0, max_tokens=max_new_tokens, seed=seed)

    @property
    def params(self) -> dict:
        return {
            "backend": "vllm",
            "model": self.model,
            "temperature": 0.0,
            "max_new_tokens": self.max_new_tokens,
            "max_model_len": self.max_model_len,
            "gpu_memory_utilization": self.gpu_memory_utilization,
            "kv_cache_dtype": self.kv_cache_dtype,
            "enable_prefix_caching": True,
        }

    def _token_ids(self, text: str) -> list[int]:
        chat = self.tokenizer.apply_chat_template(
            [{"role": "user", "content": text}], tokenize=False, add_generation_prompt=True
        )
        return self.tokenizer(chat, add_special_tokens=False)["input_ids"]

    def generate(self, texts: list[str]) -> list[str]:
        outputs = [""] * len(texts)
        requests, idx = [], []
        limit = self.max_model_len - self.max_new_tokens
        for i, t in enumerate(texts):
            ids = self._token_ids(t)
            if len(ids) > limit:
                outputs[i] = "__PROMPT_TOO_LONG__"
                continue
            requests.append({"prompt_token_ids": ids})
            idx.append(i)
        if requests:
            for i, out in zip(idx, self.llm.generate(requests, self.sampling, use_tqdm=False)):
                outputs[i] = out.outputs[0].text
        return outputs


def _as_bool(v):
    if isinstance(v, bool):
        return v
    if isinstance(v, str) and v.strip().lower() in ("true", "false"):
        return v.strip().lower() == "true"
    return None


def parse_output(text: str):
    """Return a normalized dict, or None if the output is not a usable JSON object."""
    candidates = [text.strip()]
    start, end = text.find("{"), text.rfind("}")
    if start != -1 and end > start:
        candidates.append(text[start : end + 1])
    for cand in candidates:
        cand = re.sub(r"^```(?:json)?\s*|\s*```$", "", cand.strip())
        try:
            obj = json.loads(cand)
        except json.JSONDecodeError:
            continue
        if not isinstance(obj, dict):
            continue
        label = obj.get("label")
        if isinstance(label, str) and label.strip() in ("0", "1"):
            label = int(label)
        if isinstance(label, bool) or label not in (0, 1):
            continue
        try:
            conf = float(obj.get("confidence"))
        except (TypeError, ValueError):
            conf = None
        reasons = obj.get("failure_reasons", [])
        if not isinstance(reasons, list):
            reasons = [reasons]
        return {
            "pred_label_raw": int(label),
            "confidence_raw": conf,
            **{k: _as_bool(obj.get(k)) for k in BOOL_KEYS},
            "failure_reasons": ";".join(str(r) for r in reasons if r not in (None, "")),
        }
    return None


class PredictionCache:
    """Append-only JSONL cache keyed by (prompt_hash, GSE, GSM)."""

    def __init__(self, path):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.records = {}
        if self.path.exists():
            with open(self.path) as f:
                for line in f:
                    line = line.strip()
                    if not line:
                        continue
                    try:
                        r = json.loads(line)
                    except json.JSONDecodeError:  # partial line from an interrupted write
                        continue
                    self.records[(r["prompt_hash"], r["GSE"], r["GSM"])] = r

    def get(self, phash, gse, gsm):
        return self.records.get((phash, gse, gsm))

    def add_many(self, records):
        with open(self.path, "a") as f:
            for r in records:
                f.write(json.dumps(r, ensure_ascii=False) + "\n")
                self.records[(r["prompt_hash"], r["GSE"], r["GSM"])] = r
            f.flush()
            os.fsync(f.fileno())


def classify(
    df: pd.DataFrame,
    template: str,
    model: GemmaVLLM,
    cache: PredictionCache,
    chunk_size: int = 1024,
    desc: str = "classify",
) -> pd.DataFrame:
    """Classify every row of df with template; already-cached rows are skipped."""
    phash = prompt_id(template)
    todo = [i for i, (g, s) in enumerate(zip(df["GSE"], df["GSM"])) if cache.get(phash, g, s) is None]
    for start in tqdm(range(0, len(todo), chunk_size), desc=desc, disable=not todo):
        rows = df.iloc[todo[start : start + chunk_size]]
        texts = [render(template, format_metadata(r)) for r in rows.to_dict("records")]
        raw = model.generate(texts)
        parsed = [parse_output(t) for t in raw]
        retry = [i for i, p in enumerate(parsed) if p is None and raw[i] != "__PROMPT_TOO_LONG__"]
        if retry:
            raw_retry = model.generate([texts[i] + RETRY_SUFFIX for i in retry])
            for i, t in zip(retry, raw_retry):
                p = parse_output(t)
                if p is not None:
                    parsed[i], raw[i] = p, t
                else:
                    raw[i] = raw[i] + "\n---RETRY---\n" + t
        records = []
        for (gse, gsm), p, t in zip(rows[KEY].itertuples(index=False), parsed, raw):
            rec = {"prompt_hash": phash, "GSE": gse, "GSM": gsm, "raw_output": t}
            if p is None:
                rec.update({"pred_label_raw": None, "confidence_raw": None, "failure_reasons": "",
                            **{k: None for k in BOOL_KEYS}, "parse_error": True})
            else:
                rec.update({**p, "parse_error": False})
            records.append(rec)
        cache.add_many(records)

    out = [cache.get(phash, g, s) for g, s in zip(df["GSE"], df["GSM"])]
    res = pd.DataFrame(out)[KEY + RESULT_COLS]
    res["prompt_hash"] = phash
    if "Label" in df.columns:
        res.insert(2, "true_label", df["Label"].to_numpy())
    return res
