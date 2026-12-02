"""Build refs.bib from Crossref metadata for a fixed DOI list.

Only entries returned by Crossref are written; the script fails if a DOI does
not resolve.  Titles are normalised and compared again by check_bib.py.
"""
from __future__ import annotations

import json
import re
import time
import urllib.request
import urllib.parse
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DOIS = {
    "reid1997dynamic": "10.1016/S0734-743X(97)00016-X",
    "tan2005partI": "10.1016/j.jmps.2005.05.007",
    "tan2005partII": "10.1016/j.jmps.2005.05.003",
    "harrigan2010correct": "10.1016/j.ijimpeng.2009.03.011",
    "shen2013double": "10.1016/j.ijsolstr.2012.09.021",
    "shen2014investigation": "10.1016/j.ijimpeng.2014.02.015",
    "zheng2012continuum": "10.1016/j.ijimpeng.2011.09.009",
    "zheng2005dynamic": "10.1016/j.ijimpeng.2005.05.007",
    "gupta2021closed": "10.1016/j.taml.2021.100288",
    "karagiozova2004layered": "10.1016/j.ijsolstr.2003.10.006",
    "karagiozova2004square": "10.1016/S0734-743X(03)00061-7",
    "gibson1997cellular": "10.1017/CBO9781139878326",
    "deshpande2000isotropic": "10.1016/S0022-5096(99)00082-4",
    "lopatnikov2003taylor": "10.1016/S0263-8223(03)00039-4",
    "elnasri2007partI": "10.1016/j.jmps.2007.04.005",
    "pattofatto2007partII": "10.1016/j.jmps.2007.04.004",
    "sun2018dynamic": "10.1016/j.ijimpeng.2017.10.006",
    "barnes2014dynamic": "10.1016/j.ijsolstr.2013.11.019",
    "gaitanaros2014dynamic": "10.1016/j.ijsolstr.2013.11.020",
    "zhou2024low": "10.1016/j.ijimpeng.2023.104808",
    "qi2017impact": "10.1016/j.compstruct.2017.08.020",
    "papka1994inplane": "10.1016/0022-5096(94)90085-X",
    "ruan2003inplane": "10.1016/S0734-743X(02)00056-8",
    "hu2010dynamic": "10.1016/j.ijimpeng.2009.12.001",
}


def fetch(doi: str) -> dict:
    url = "https://api.crossref.org/works/" + urllib.parse.quote(doi)
    req = urllib.request.Request(url, headers={"User-Agent": "bilayer-arrest-bib/1.0 (mailto:research@example.org)"})
    last = None
    for attempt in range(5):
        try:
            with urllib.request.urlopen(req, timeout=30) as r:
                return json.loads(r.read().decode("utf-8"))["message"]
        except Exception as exc:  # rate limit / transient
            last = exc
            time.sleep(3.0 * (attempt + 1))
    raise RuntimeError(f"Crossref failed for {doi}: {last}")


def norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", " ", s.lower()).strip()


def main() -> None:
    entries = []
    meta = []
    for key, doi in DOIS.items():
        m = fetch(doi)
        title = (m.get("title") or [""])[0]
        authors = m.get("author") or []
        au = " and ".join(
            f"{a.get('family','')}, {a.get('given','')}".strip(", ") for a in authors
        )
        year = (m.get("issued", {}).get("date-parts") or [[None]])[0][0]
        journal = (m.get("container-title") or [""])[0]
        vol = m.get("volume", "")
        pages = m.get("page", "")
        typ = "book" if m.get("type") == "book" else "article"
        fields = [f"  author = {{{au}}}", f"  title = {{{title}}}", f"  year = {{{year}}}"]
        if typ == "article":
            fields += [f"  journal = {{{journal}}}", f"  volume = {{{vol}}}", f"  pages = {{{pages}}}",
                       f"  doi = {{{doi}}}"]
            entries.append("@article{" + key + ",\n" + ",\n".join(fields) + "\n}")
        else:
            fields += [f"  publisher = {{{m.get('publisher','')}}}", f"  doi = {{{doi}}}"]
            entries.append("@book{" + key + ",\n" + ",\n".join(fields) + "\n}")
        meta.append({"key": key, "doi": doi, "title": title, "year": year})
        time.sleep(1.5)
    (ROOT / "paper" / "refs.bib").write_text("\n\n".join(entries) + "\n", encoding="utf-8")
    (ROOT / "logs" / "bib_meta.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False),
                                                 encoding="utf-8")
    print(f"wrote {len(entries)} entries")


if __name__ == "__main__":
    import urllib.parse  # noqa: F401
    main()
