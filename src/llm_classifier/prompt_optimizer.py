"""Generation-wise prompt optimization following CLAUDE.md.

Generation 0 = zero-shot seed prompt. Generation g >= 1 = instruction revised by Claude from
generation g-1 TRAIN information only + a few-shot block rebuilt from scratch from generation g-1
TRAIN errors (<= 5 positive-class errors, <= 5 negative-class errors, seeded random choice). Each
selected train error is only a template: Claude writes one synthetic analogous record per source
(same class, cues and ambiguity; different wording / identifiers), and only the synthetic records,
checked for verbatim overlap with the train metadata, are inserted into the prompt.
Every generation is classified on the full train and full validation splits. Validation metrics
are only stored (for final selection); no validation example or error ever reaches Claude or the
prompt. The test split is never loaded here.
"""

import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd

from .evaluate import evaluate_predictions
from .inference import BOOL_KEYS, PredictionCache, classify
from .data import PROMPT_COLS
from .prompt import PLACEHOLDER, format_metadata, prompt_id, validate_template
from .utils import now, write_json

POSITIVE_LABEL = 1
MAX_POS_FEWSHOT = 5
MAX_NEG_FEWSHOT = 5
FEWSHOT_BUDGET_CHARS = 1500  # display budget per few-shot example (the classified sample keeps the full budget)
SOURCE_BUDGET_CHARS = 6000  # metadata shown to Claude per source train error when synthesizing
NGRAM = 8  # word n-gram length for the verbatim-copy check
MAX_NGRAM_OVERLAP = 0.15  # max share of a synthetic example's 8-grams found in any train row of its source GSE
METADATA_HEADER = "Metadata for this GSM sample:"
REQUIRED_OUTPUT_KEYS = [*BOOL_KEYS, "label", "confidence", "failure_reasons"]
METRIC_COLS = ["accuracy", "precision", "recall", "F1", "specificity", "FPR",
               "TP", "FP", "TN", "FN", "parse_error_count"]

OPTIMIZER_INSTRUCTIONS = """\
You are revising the INSTRUCTION part of a classification prompt for another language model (Gemma).

Do not classify the samples yourself. Revise the instruction so that Gemma makes fewer errors of
the kinds shown below. All examples and metrics below come from the TRAINING split only.

Rules:
- Analyse WHY Gemma made the errors (e.g. study-level vs sample-level confusion, 10x vs non-10x,
  missed hippocampus/cortex subregions, missed WT/control samples, AD model vs non-AD mutant,
  over-guessing from sparse metadata) and fix the rules responsible. Preserve rules that work.
  Do not simply make the instruction longer.
- Write general rules. Do NOT copy sample-specific text, study names, GSE/GSM identifiers or URLs.
- Do NOT include any labeled examples in the instruction. A separate block of short synthetic labeled
  examples (modelled on some of these train errors) is appended automatically after the instruction, followed by the metadata of the sample to classify.
- Do NOT include the placeholder {{METADATA}} or a "Metadata for this GSM sample" header.
- Keep the output contract unchanged: Gemma must return ONLY one JSON object with exactly these keys:
  "assay_10x_sc_or_sn" (bool), "target_anatomy" (bool), "wt_or_ad_sample" (bool), "label" (0/1),
  "confidence" (0.0-1.0), "failure_reasons" (list of short category labels such as "non_10x",
  "wrong_tissue", "non_ad_mutant", "insufficient_evidence").
- Metadata fields available to Gemma: Study_title, Overall_summary, Overall_design, Characteristics,
  GSM_title, GSM_source, Growth_protocol, Treatment_protocol, Extract_protocol.
- English. Keep it under about %(max_chars)d characters. No optimization commentary inside it.

Respond in exactly this format:
<change_summary>
2-5 short bullet points describing what you changed and why.
</change_summary>
<instruction>
(the complete revised instruction)
</instruction>
"""

SYNTHESIS_INSTRUCTIONS = """\
You are writing SYNTHETIC few-shot examples for a classification prompt executed by another model.

Each source record below is a real GEO sample (GSM) metadata record that the classifier got wrong.
For EACH source record write ONE synthetic, analogous, SHORT metadata record that:
- keeps the same ground-truth label (given; do not change it) and the same classification-relevant
  evidence pattern: the same assay cues, the same anatomy cues, the same genotype/condition cues, the
  same ambiguity, and the same split between sample-level and study-level fields (if a cue is only
  in the study description, or only in one field, keep it there; if a field is empty, leave it empty);
- has the same difficulty: do NOT add cues that are absent from the source to make the answer easier,
  and do NOT remove the misleading cues that made it hard;
- changes every incidental detail: rephrase all text in your own words, invent different sample
  names, study topic details, labs, numbers, ages and replicate IDs; never copy phrases of more than
  a few words from the source;
- contains no GSE/GSM/SRA/accession identifiers, no URLs, no author names;
- is short: about 600-1200 characters in total over all fields.

Fields (all must be present as strings, possibly empty): %(fields)s

Respond with ONLY a JSON array, one object per source in the same order, each of the form
{"source": <source number>, "fields": {<field>: <string>, ...}}
"""

TASK = ("Label = 1 only if THIS GSM sample (a) was profiled by 10x Genomics single-cell or single-nucleus "
        "RNA-seq, (b) comes from hippocampus or cortex (or a subregion), and (c) is itself WT/control or "
        "an Alzheimer-disease-related model. Sample-level metadata takes priority over the study description.")


def _fmt(x, nd=3):
    return "nan" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.{nd}f}"


def split_seed(seed_template: str) -> str:
    """Seed prompt -> instruction (everything before the metadata header)."""
    head, sep, tail = seed_template.rpartition(METADATA_HEADER)
    if not sep or tail.strip() != PLACEHOLDER:
        raise ValueError(f"seed prompt must end with '{METADATA_HEADER}' followed by {PLACEHOLDER}")
    return head.rstrip()


def fewshot_block(examples: pd.DataFrame) -> str:
    if examples.empty:
        return ""
    parts = ["Labeled reference examples (short illustrative GSM records; use them to calibrate the rules "
             "above, do not copy their labels to the sample being classified):"]
    for i, r in enumerate(examples.to_dict("records"), 1):
        parts.append(f"### Example {i}\n{format_metadata(r, budget_chars=FEWSHOT_BUDGET_CHARS)}\n"
                     f"Correct final label: {int(r['Label'])}")
    return "\n\n".join(parts)


def build_prompt(instruction: str, examples: pd.DataFrame) -> str:
    block = fewshot_block(examples)
    middle = f"\n\n{block}" if block else ""
    return f"{instruction.rstrip()}{middle}\n\n{METADATA_HEADER}\n\n{PLACEHOLDER}\n"


def _ngrams(text: str, n: int = NGRAM) -> set:
    w = re.findall(r"\w+", str(text).lower())
    return {tuple(w[i : i + n]) for i in range(len(w) - n + 1)}


def ngram_overlap(synthetic: dict, sources: list[dict]) -> float:
    """Share of the synthetic record's word 8-grams that also occur in any of the source records."""
    syn = _ngrams(" ".join(str(synthetic.get(c, "")) for c in PROMPT_COLS))
    if not syn:
        return 0.0
    src = set().union(*(_ngrams(" ".join(str(r.get(c, "")) for c in PROMPT_COLS)) for r in sources))
    return len(syn & src) / len(syn)


def errors_of(df: pd.DataFrame, pred: pd.DataFrame) -> pd.DataFrame:
    """Rows of df misclassified by pred (parse errors count as misclassified)."""
    m = df.merge(pred.drop(columns=["true_label"]), on=["GSE", "GSM"], validate="1:1")
    pe = m["parse_error"].astype(bool)
    lab = m["pred_label_raw"].fillna(-1).astype(int)
    return m[pe | (lab != m["Label"])]


class GenerationOptimizer:
    def __init__(self, gemma, claude, train_df, val_df, out_dir, prompt_dir, batch_cap,
                 seed=42, n_error_examples=8, max_instruction_chars=9000, claude_retries=3):
        self.gemma, self.claude = gemma, claude
        self.train_df, self.val_df = train_df, val_df
        self.out_dir, self.prompt_dir = Path(out_dir), Path(prompt_dir)
        self.batch_cap = batch_cap
        self.seed = seed
        self.n_err = n_error_examples
        self.max_chars = max_instruction_chars
        self.claude_retries = claude_retries
        for d in (self.out_dir / "predictions", self.out_dir / "claude", self.prompt_dir):
            d.mkdir(parents=True, exist_ok=True)
        self.cache = PredictionCache(self.out_dir / "prediction_cache.jsonl")
        self.train_keys = set(zip(train_df["GSE"], train_df["GSM"]))
        self.history = []

    # ---------- few-shot selection (train errors of the current generation only) ----------

    def select_fewshot(self, train_err: pd.DataFrame, gen: int) -> pd.DataFrame:
        rng = np.random.default_rng(self.seed + gen)
        pos = train_err[train_err["Label"] == POSITIVE_LABEL]
        neg = train_err[train_err["Label"] != POSITIVE_LABEL]
        pick_pos = pos.iloc[rng.permutation(len(pos))[:MAX_POS_FEWSHOT]]
        pick_neg = neg.iloc[rng.permutation(len(neg))[:MAX_NEG_FEWSHOT]]
        ex = pd.concat([pick_pos, pick_neg])
        return ex.iloc[rng.permutation(len(ex))]  # mix classes in the block

    def check_fewshot(self, ex: pd.DataFrame, train_err: pd.DataFrame):
        """ex = synthetic examples with source_GSE / source_GSM of their train template."""
        keys = set(zip(ex["source_GSE"], ex["source_GSM"])) if not ex.empty else set()
        err_keys = set(zip(train_err["GSE"], train_err["GSM"]))
        n_pos = int((ex["Label"] == POSITIVE_LABEL).sum())
        problems = []
        if not keys <= self.train_keys:
            problems.append("few-shot example outside the train split")
        if not keys <= err_keys:
            problems.append("few-shot example not misclassified by the current generation")
        if n_pos > MAX_POS_FEWSHOT or len(ex) - n_pos > MAX_NEG_FEWSHOT or len(ex) > 10:
            problems.append("few-shot class limit exceeded")
        if len(keys) != len(ex):
            problems.append("duplicate few-shot example")
        if not ex.empty:
            src = train_err.set_index(["GSE", "GSM"])["Label"]
            if any(src[k] != lab for k, lab in zip(zip(ex["source_GSE"], ex["source_GSM"]), ex["Label"])):
                problems.append("synthetic example label differs from its source")
            if (ex["ngram_overlap"] > MAX_NGRAM_OVERLAP).any():
                problems.append("synthetic example copies its source train text")
            if validate_template(fewshot_block(ex) + PLACEHOLDER):
                problems.append("few-shot block contains identifiers or URLs")
        if problems:
            raise RuntimeError("LEAKAGE / protocol check failed: " + "; ".join(problems))

    # ---------- synthetic few-shot examples (templates = selected train errors) ----------

    def synthesize_fewshot(self, sources: pd.DataFrame, gen: int) -> pd.DataFrame:
        if sources.empty:
            return pd.DataFrame(columns=[*PROMPT_COLS, "Label", "source_GSE", "source_GSM", "ngram_overlap"])
        assert set(zip(sources["GSE"], sources["GSM"])) <= self.train_keys
        blocks = []
        for i, r in enumerate(sources.to_dict("records"), 1):
            wrong = "unparseable output" if r["parse_error"] else f"label {r['pred_label_raw']}"
            blocks.append(f"### Source {i} (ground-truth label {int(r['Label'])}; classifier wrongly gave {wrong})\n"
                          f"{format_metadata(r, budget_chars=SOURCE_BUDGET_CHARS)}")
        message = (SYNTHESIS_INSTRUCTIONS % {"fields": ", ".join(PROMPT_COLS)} + "\n## Task definition\n" + TASK
                   + "\n\n## Source records (training split)\n\n" + "\n\n".join(blocks))
        log = self.out_dir / "claude"
        (log / f"gen_{gen:02d}_fewshot_request.txt").write_text(message)
        # verbatim check against every train row of the source GSEs (studies share boilerplate text)
        gse_rows = {g: self.train_df[self.train_df["GSE"] == g].to_dict("records") for g in set(sources["GSE"])}
        for attempt in range(1, self.claude_retries + 1):
            response = self.claude.complete(message)
            (log / f"gen_{gen:02d}_fewshot_response_{attempt}.txt").write_text(response)
            problems, rows = [], []
            try:
                text = response[response.find("[") : response.rfind("]") + 1]
                items = {int(it["source"]): it["fields"] for it in json.loads(text)}
            except (ValueError, KeyError, TypeError) as e:
                items, problems = {}, [f"response is not the requested JSON array ({e})"]
            for i, r in enumerate(sources.to_dict("records"), 1):
                f = items.get(i)
                if not isinstance(f, dict):
                    problems.append(f"source {i}: missing")
                    continue
                syn = {c: re.sub(r"\s+", " ", str(f.get(c) or "")).strip() for c in PROMPT_COLS}
                ov = ngram_overlap(syn, gse_rows[r["GSE"]])
                if ov > MAX_NGRAM_OVERLAP:
                    problems.append(f"source {i}: {ov:.0%} of 8-word phrases copied from the source study")
                if validate_template("\n".join(syn.values()) + PLACEHOLDER):
                    problems.append(f"source {i}: contains accession identifiers or URLs")
                rows.append({**syn, "Label": int(r["Label"]), "source_GSE": r["GSE"], "source_GSM": r["GSM"],
                             "ngram_overlap": ov})
            if not problems:
                return pd.DataFrame(rows)
            print(f"[gen {gen:02d}] rejected synthetic few-shot output: {problems}", flush=True)
            message += ("\n\nYour previous answer was rejected for these reasons: " + "; ".join(problems)
                        + ". Answer again, for all sources, in the required format.")
        raise RuntimeError(f"Claude failed to produce valid synthetic few-shot examples for gen {gen}")

    # ---------- Claude instruction revision (train-only message) ----------

    @staticmethod
    def _example_block(rows: pd.DataFrame) -> str:
        blocks = []
        for i, r in enumerate(rows.to_dict("records"), 1):
            text = f"### Train error {i}\n{format_metadata(r, budget_chars=2500)}\nCorrect label: {r['Label']}\n"
            if r["parse_error"]:
                text += f"Gemma output was NOT parseable JSON: {str(r['raw_output'])[:300]!r}\n"
            else:
                text += ("Gemma said: " + ", ".join(f"{k}={r[k]}" for k in BOOL_KEYS)
                         + f", label={r['pred_label_raw']}, failure_reasons=[{r['failure_reasons']}]\n")
            blocks.append(text)
        return "\n".join(blocks) if blocks else "(none)"

    @staticmethod
    def _criterion_summary(err: pd.DataFrame, kind: str) -> str:
        if err.empty:
            return f"No {kind}."
        parsed = err[~err["parse_error"].astype(bool)]
        lines = [f"{len(err)} {kind} ({int(err['parse_error'].sum())} parse errors)."]
        for k in BOOL_KEYS:
            lines.append(f"  {k}=false in {int((parsed[k] == False).sum())}, "  # noqa: E712
                         f"=true in {int((parsed[k] == True).sum())}")  # noqa: E712
        return "\n".join(lines)

    def build_message(self, instruction: str, train_m: dict, train_err_full: pd.DataFrame, gen: int) -> str:
        rng = np.random.default_rng(self.seed + 10_000 + gen)

        def sample(df):  # prefer one row per GSE so one big study does not dominate
            df = df.iloc[rng.permutation(len(df))]
            first = df.drop_duplicates("GSE")
            return pd.concat([first, df.drop(first.index)]).head(self.n_err)

        fn = train_err_full[train_err_full["Label"] == POSITIVE_LABEL]
        fp = train_err_full[train_err_full["Label"] != POSITIVE_LABEL]
        hist = "\n".join(f"- Gen {h['generation']}: train F1={_fmt(h['train_F1'])} precision="
                         f"{_fmt(h['train_precision'])} recall={_fmt(h['train_recall'])} | "
                         f"{re.sub(r'\s+', ' ', h['change_summary'])[:300]}" for h in self.history[-5:])
        return "\n".join([
            OPTIMIZER_INSTRUCTIONS % {"max_chars": self.max_chars},
            "## Task the instruction must solve",
            TASK,
            f"\n## Current prompt on the TRAIN split (n={train_m['n']}, positive class = label 1)",
            f"accuracy={_fmt(train_m['accuracy'])} F1={_fmt(train_m['F1'])} precision={_fmt(train_m['precision'])} "
            f"recall={_fmt(train_m['recall'])} TP={train_m['TP']} FP={train_m['FP']} TN={train_m['TN']} "
            f"FN={train_m['FN']} parse_errors={train_m['parse_error_count']}",
            "\n## Train-metric history (train split only)",
            hist or "(none)",
            "\n## Criterion-level breakdown of train errors (Gemma's own booleans)",
            self._criterion_summary(fn, "false negatives"),
            self._criterion_summary(fp, "false positives"),
            f"\n## Train FALSE NEGATIVES (label 1, Gemma did not output 1) [{min(len(fn), self.n_err)} of {len(fn)}]",
            self._example_block(sample(fn)),
            f"\n## Train FALSE POSITIVES (label 0, Gemma output 1) [{min(len(fp), self.n_err)} of {len(fp)}]",
            self._example_block(sample(fp)),
            "\n## Current instruction (to revise)",
            "<current_instruction>", instruction, "</current_instruction>",
        ])

    def _parse_claude(self, text: str):
        p = re.search(r"<instruction>\s*(.*?)\s*</instruction>", text, re.S)
        s = re.search(r"<change_summary>\s*(.*?)\s*</change_summary>", text, re.S)
        if not p:
            return None, None, ["response has no <instruction>...</instruction> block"]
        instr = p.group(1).strip()
        problems = [q for q in validate_template(instr + "\n" + PLACEHOLDER) if PLACEHOLDER not in q]
        if PLACEHOLDER in instr:
            problems.append("instruction must not contain {{METADATA}}")
        if METADATA_HEADER in instr:
            problems.append(f"instruction must not contain '{METADATA_HEADER}'")
        missing = [k for k in REQUIRED_OUTPUT_KEYS if k not in instr]
        if missing:
            problems.append(f"output JSON keys missing: {missing}")
        if len(instr) > self.max_chars * 1.25:
            problems.append(f"instruction too long ({len(instr)} chars)")
        return instr, (s.group(1).strip() if s else ""), problems

    def revise(self, instruction, train_m, train_err_full, gen):
        message = self.build_message(instruction, train_m, train_err_full, gen)
        # Guard: no validation row may appear in the message (only train rows are passed in).
        assert set(zip(train_err_full["GSE"], train_err_full["GSM"])) <= self.train_keys
        log = self.out_dir / "claude"
        (log / f"gen_{gen:02d}_request.txt").write_text(message)
        for attempt in range(1, self.claude_retries + 1):
            response = self.claude.complete(message)
            (log / f"gen_{gen:02d}_response_{attempt}.txt").write_text(response)
            instr, summary, problems = self._parse_claude(response)
            if not problems:
                return instr, summary
            print(f"[gen {gen:02d}] rejected Claude output: {problems}", flush=True)
            message += ("\n\nYour previous answer was rejected for these reasons: " + "; ".join(problems)
                        + ". Answer again in the required format.")
        raise RuntimeError(f"Claude failed to produce a valid instruction for gen {gen}")

    # ---------- evaluation ----------

    def _classify(self, df, template, gen, split):
        pred = classify(df, template, self.gemma, self.cache, chunk_size=self.batch_cap,
                        desc=f"gen{gen:02d}-{split}")
        pred.drop(columns="raw_output").to_csv(self.out_dir / "predictions" / f"gen_{gen:02d}_{split}.csv",
                                               index=False)
        return pred

    def run_generation(self, gen, instruction, examples, summary, parent_hash):
        template = build_prompt(instruction, examples)
        if problems := validate_template(template):
            raise RuntimeError(f"gen {gen} prompt invalid: {problems}")
        phash = prompt_id(template)
        (self.prompt_dir / f"gen_{gen:02d}.txt").write_text(template)
        train_pred = self._classify(self.train_df, template, gen, "train")
        tm = evaluate_predictions(train_pred)
        val_pred = self._classify(self.val_df, template, gen, "validation")
        vm = evaluate_predictions(val_pred)
        n_pos = int((examples["Label"] == POSITIVE_LABEL).sum()) if not examples.empty else 0
        record = {
            "generation": gen, "prompt_hash": phash, "parent_prompt_hash": parent_hash,
            "prompt_path": str((self.prompt_dir / f"gen_{gen:02d}.txt")), "prompt_chars": len(template),
            "instruction_chars": len(instruction),
            "n_fewshot_pos": n_pos, "n_fewshot_neg": len(examples) - n_pos,
            **{f"train_{k}": tm[k] for k in METRIC_COLS}, **{f"val_{k}": vm[k] for k in METRIC_COLS},
            "change_summary": summary, "evaluated_at": now(),
        }
        write_json(self.prompt_dir / f"gen_{gen:02d}.json", {
            **record, "instruction": instruction, "full_prompt": template,
            "fewshot_examples": examples.to_dict("records") if not examples.empty else [],
            "fewshot_source_ids": (examples[["source_GSE", "source_GSM", "Label"]].to_dict("records")
                                   if not examples.empty else []),
            "fewshot_type": "synthetic analogues of selected train errors" if gen > 0 else None,
            "fewshot_selection_seed": self.seed + gen if gen > 0 else None,
            "fewshot_source": f"generation {gen - 1} train errors" if gen > 0 else None,
            "positive_class": POSITIVE_LABEL,
            "train_metrics": tm, "validation_metrics": vm,
            "train_predictions": f"predictions/gen_{gen:02d}_train.csv",
            "validation_predictions": f"predictions/gen_{gen:02d}_validation.csv",
        })
        self.history.append(record)
        pd.DataFrame(self.history).to_csv(self.out_dir / "history.csv", index=False)
        print(f"[gen {gen:02d}] fewshot pos={record['n_fewshot_pos']} neg={record['n_fewshot_neg']} | "
              f"TRAIN acc={_fmt(tm['accuracy'])} P={_fmt(tm['precision'])} R={_fmt(tm['recall'])} "
              f"F1={_fmt(tm['F1'])} | VAL acc={_fmt(vm['accuracy'])} P={_fmt(vm['precision'])} "
              f"R={_fmt(vm['recall'])} F1={_fmt(vm['F1'])} | parse_err train={tm['parse_error_count']} "
              f"val={vm['parse_error_count']}", flush=True)
        return template, train_pred, tm

    def run(self, seed_template: str, generations: int):
        instruction = split_seed(seed_template)
        gen0 = build_prompt(instruction, pd.DataFrame())
        assert gen0 == seed_template, "gen-0 prompt must equal the seed prompt exactly"
        template, train_pred, tm = self.run_generation(0, instruction, pd.DataFrame(), "zero-shot seed prompt", "")
        for gen in range(1, generations + 1):
            train_err = errors_of(self.train_df, train_pred)  # errors of generation gen-1 on TRAIN
            sources = self.select_fewshot(train_err, gen)  # rebuilt from scratch, not cumulative
            examples = self.synthesize_fewshot(sources, gen)
            self.check_fewshot(examples, train_err)
            instruction, summary = self.revise(instruction, tm, train_err, gen)
            template, train_pred, tm = self.run_generation(gen, instruction, examples, summary, prompt_id(template))
        return pd.DataFrame(self.history)


def select_generation(history: pd.DataFrame, tol: float = 0.005) -> pd.Series:
    """Predefined rule: max validation F1; generations within `tol` of it count as similar, and among
    those the simplest prompt wins (fewest few-shot examples, then shortest prompt, then earliest)."""
    h = history.copy()
    best = h["val_F1"].max()
    similar = h[h["val_F1"] >= best - tol].copy()
    similar["n_fewshot"] = similar["n_fewshot_pos"] + similar["n_fewshot_neg"]
    return similar.sort_values(["n_fewshot", "prompt_chars", "generation"]).iloc[0]
