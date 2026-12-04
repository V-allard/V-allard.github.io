#!/usr/bin/env python3
"""Met à jour _data/metrics.json avec les statistiques de citations INSPIRE-HEP.

Lancé chaque mois par .github/workflows/update-metrics.yml.
N'utilise que la bibliothèque standard de Python.
En cas d'erreur ou de résultat vide, le fichier existant n'est pas modifié.
"""
import datetime
import json
import os
import sys
import urllib.parse
import urllib.request

ORCID = "0000-0001-8960-1803"
API = "https://inspirehep.net/api"
OUT = os.path.join(os.path.dirname(__file__), "..", "_data", "metrics.json")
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


def papers(recid):
    """Toutes les publications du profil (essaie plusieurs requêtes, garde la première non vide)."""
    queries = []
    if recid:
        queries.append(f"authors.recid:{recid}")
    queries.append(f'authors.ids.value:"{ORCID}"')
    for q in queries:
        hits = get("literature", q=q, size=250,
                   fields="citation_count,citation_count_without_self_citations,titles,document_type")["hits"]["hits"]
        if hits:
            return [h["metadata"] for h in hits]
    return []


def h_index(counts):
    counts = sorted(counts, reverse=True)
    return sum(1 for i, c in enumerate(counts, 1) if c >= i)


def main():
    recid, profile_url = author_profile()
    docs = papers(recid)
    if not docs:
        print("Aucune publication trouvée sur INSPIRE-HEP : fichier inchangé.", file=sys.stderr)
        return 1
    counts = [d.get("citation_count", 0) or 0 for d in docs]
    today = datetime.date.today()
    data = {
        "source": "INSPIRE-HEP",
        "profile_url": profile_url or f"https://inspirehep.net/search?p=a%20{ORCID}",
        "papers": len(docs),
        "citations": sum(counts),
        "citations_without_self": sum(d.get("citation_count_without_self_citations", 0) or 0 for d in docs),
        "h_index": h_index(counts),
        "i10_index": sum(1 for c in counts if c >= 10),
        "updated": today.isoformat(),
        "updated_label": f"{MONTHS[today.month - 1]} {today.year}",
        "titles": sorted((d.get("titles") or [{}])[0].get("title", "?") for d in docs),
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=2)
        f.write("\n")
    print(json.dumps({k: v for k, v in data.items() if k != "titles"}, ensure_ascii=False))
    print(f"{len(docs)} publications :", *data["titles"], sep="\n  - ")
    return 0


if __name__ == "__main__":
    sys.exit(main())
