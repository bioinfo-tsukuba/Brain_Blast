import datetime
import hashlib
import json
import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]


def text_hash(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]


def file_hash(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()[:16]


def now() -> str:
    return datetime.datetime.now().isoformat(timespec="seconds")


def write_json(path, obj) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=2, ensure_ascii=False, default=str)
    os.replace(tmp, path)


def read_json(path):
    with open(path) as f:
        return json.load(f)


def write_run_log(name: str, info: dict) -> Path:
    """Save reproducibility info (model, prompt hash, inputs, params, seed, date)."""
    stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    path = REPO_ROOT / "logs" / f"{name}_{stamp}.json"
    write_json(path, {"run_date": now(), **info})
    return path


def model_display_name(model: str) -> str:
    """'.../models--google--gemma-4-31B-it/snapshots/<hash>' -> 'google/gemma-4-31B-it'."""
    for part in reversed(Path(model).parts):
        if part.startswith("models--"):
            return part[len("models--"):].replace("--", "/")
    return Path(model).name
