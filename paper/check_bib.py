"""Verify every refs.bib DOI against Crossref and compare the title."""
from __future__ import annotations

import csv
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", " ", s.lower()).strip()


def fetch(doi: str) -> dict:
    url = "https://api.crossref.org/works/" + urllib.parse.quote(doi)
    req = urllib.request.Request(url, headers={"User-Agent": "bilayer-arrest-bib/1.0 (mailto:research@example.org)"})
    last = None
    for attempt in range(5):
        try:
            with urllib.request.urlopen(req, timeout=30) as r:
                return json.loads(r.read().decode("utf-8"))["message"]
        except Exception as exc:
            last = exc
            time.sleep(3.0 * (attempt + 1))
    raise RuntimeError(str(last))


def main() -> None:
    text = (ROOT / "paper" / "refs.bib").read_text(encoding="utf-8")
    blocks = re.split(r"\n(?=@)", text)
    rows = []
    for b in blocks:
        if not b.strip():
            continue
        key = re.search(r"@\w+\{([^,]+),", b).group(1)
        doi = re.search(r"doi\s*=\s*\{([^}]+)\}", b).group(1)
        title = re.search(r"title\s*=\s*\{([^}]+)\}", b).group(1)
        m = fetch(doi)
        ct = (m.get("title") or [""])[0]
        ok = norm(title)[:60] == norm(ct)[:60] or norm(title) in norm(ct) or norm(ct) in norm(title)
        rows.append(dict(key=key, doi=doi, title=title, crossref_title=ct,
                         title_match="yes" if ok else "no"))
        print(("OK  " if ok else "MISMATCH ") + key + " | " + ct[:70])
        time.sleep(1.0)
    out = ROOT / "logs" / "bib_check.csv"
    with out.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    bad = [r for r in rows if r["title_match"] != "yes"]
    print(f"{len(rows)} entries, {len(bad)} title mismatches -> {out}")
    if bad:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
