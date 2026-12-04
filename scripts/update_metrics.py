#!/usr/bin/env python3
"""Met à jour _data/metrics.json avec les statistiques de citations INSPIRE-HEP.

Lancé chaque mois par .github/workflows/update-metrics.yml.
La liste des articles est lue sur la page Publications (liens doi.org) :
chaque article est cherché sur INSPIRE par son DOI, ce qui évite les homonymes.
Un article ajouté à la page est donc compté automatiquement le mois suivant.
N'utilise que la bibliothèque standard de Python.
En cas d'erreur ou de résultat vide, le fichier existant n'est pas modifié.
"""
import datetime
import json
import os
import re
import sys
import urllib.parse
import urllib.request

ORCID = "0000-0001-8960-1803"
API = "https://inspirehep.net/api"
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
OUT = os.path.join(ROOT, "_data", "metrics.json")
PUBLICATIONS = os.path.join(ROOT, "pages", "publications", "index.html")
MONTHS = ["January", "February", "March", "April", "May", "June", "July",
          "August", "September", "October", "November", "December"]


def get(path, **params):
    url = f"{API}/{path}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(url, headers={
        "Accept": "application/json",
        "User-Agent": "v-allard.github.io metrics updater (valentin.allard@yonsei.ac.kr)",
    })
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.load(r)


def author_profile():
    """Profil INSPIRE relié à l'ORCID : numéro d'enregistrement et adresse de la page."""
    hits = get("authors", q=f'ids.value:"{ORCID}"', fields="control_number,name")["hits"]["hits"]
    if not hits:
        return None, None
    recid = hits[0]["metadata"]["control_number"]
    return recid, f"https://inspirehep.net/authors/{recid}"


def page_dois():
    """DOI de tous les articles listés sur la page Publications, dans l'ordre, sans doublon."""
    html = open(PUBLICATIONS, encoding="utf-8").read()
    dois = re.findall(r'href="https?://(?:dx\.)?doi\.org/([^"]+)"', html)
    return list(dict.fromkeys(d.strip().lower() for d in dois))


def paper_by_doi(doi):
    hits = get("literature", q=f'doi:"{doi}"', size=1,
               fields="citation_count,citation_count_without_self_citations,titles")["hits"]["hits"]
    return hits[0]["metadata"] if hits else None


def h_index(counts):
    counts = sorted(counts, reverse=True)
    return sum(1 for i, c in enumerate(counts, 1) if c >= i)


def main():
    dois = page_dois()
    if not dois:
        print("Aucun DOI trouvé sur la page Publications : fichier inchangé.", file=sys.stderr)
        return 1
    docs, missing = [], []
    for doi in dois:
        meta = paper_by_doi(doi)
        (docs.append(meta) if meta else missing.append(doi))
    if not docs:
        print("Aucun article trouvé sur INSPIRE-HEP : fichier inchangé.", file=sys.stderr)
        return 1
    try:
        _, profile_url = author_profile()
    except Exception:
        profile_url = None
    counts = [d.get("citation_count", 0) or 0 for d in docs]
    today = datetime.date.today()
    data = {
        "source": "INSPIRE-HEP",
        "profile_url": profile_url or "https://inspirehep.net/search?p=a%20Allard%2C%20Valentin",
        "papers": len(docs),
        "citations": sum(counts),
        "citations_without_self": sum(d.get("citation_count_without_self_citations", 0) or 0 for d in docs),
        "h_index": h_index(counts),
        "i10_index": sum(1 for c in counts if c >= 10),
        "updated": today.isoformat(),
        "updated_label": f"{MONTHS[today.month - 1]} {today.year}",
        "not_in_inspire": missing,
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=2)
        f.write("\n")
    print(json.dumps(data, ensure_ascii=False, indent=2))
    for d, c in sorted(zip(docs, counts), key=lambda x: -x[1]):
        print(f"  {c:4d}  {(d.get('titles') or [{}])[0].get('title', '?')}")
    if missing:
        print("Absents d'INSPIRE-HEP :", *missing, sep="\n  - ")
    return 0


if __name__ == "__main__":
    sys.exit(main())
