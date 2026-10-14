import re

from .data import PROMPT_COLS
from .utils import text_hash

PLACEHOLDER = "{{METADATA}}"

# Columns are shortened in this order (last = trimmed first) when metadata is too long.
KEEP_PRIORITY = [
    "Characteristics",
    "GSM_title",
    "GSM_source",
    "Extract_protocol",
    "Treatment_protocol",
    "Overall_design",
    "Study_title",
    "Overall_summary",
    "Growth_protocol",
]

DEFAULT_BUDGET_CHARS = 16000
MIN_KEEP_CHARS = 400


def _clean(value) -> str:
    return re.sub(r"\s+", " ", str(value or "")).strip()


def format_metadata(row, budget_chars: int = DEFAULT_BUDGET_CHARS) -> str:
    values = {c: _clean(row.get(c, "")) for c in PROMPT_COLS}
    overflow = sum(len(v) for v in values.values()) - budget_chars
    # Trim lowest-priority columns first; never trim the sample-level fields below MIN_KEEP_CHARS.
    for col in reversed(KEEP_PRIORITY):
        if overflow <= 0:
            break
        cut = min(overflow, max(0, len(values[col]) - MIN_KEEP_CHARS))
        if cut > 0:
            values[col] = values[col][: len(values[col]) - cut].rstrip() + " [truncated]"
            overflow -= cut
    return "\n".join(f"{c}: {values[c]}" for c in PROMPT_COLS)


def validate_template(template: str) -> list[str]:
    """Return a list of problems; empty means the template is usable."""
    problems = []
    if template.count(PLACEHOLDER) != 1:
        problems.append(f"template must contain {PLACEHOLDER} exactly once")
    if re.search(r"\bGS[EM]\d{3,}", template):
        problems.append("template contains GSE/GSM identifiers")
    if re.search(r"https?://|www\.", template):
        problems.append("template contains URLs")
    return problems


def render(template: str, metadata: str) -> str:
    return template.replace(PLACEHOLDER, metadata)


def prompt_id(template: str) -> str:
    return text_hash(template)
