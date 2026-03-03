#!/usr/bin/env python3
import os
import sys
import json
import time
import shutil
import argparse
import re
import requests

UNIPROT_BASE = "https://rest.uniprot.org/uniprotkb/search"
NEXT_LINK_RE = re.compile(r'<([^>]+)>;\s*rel="next"')
CACHE_FILE = os.path.join(os.path.dirname(__file__), "uniprot_cache.json")
RETRY_HTTP = {429, 500, 502, 503, 504}


def load_cache(path):
    if os.path.isfile(path):
        try:
            with open(path, "r") as f:
                return json.load(f)
        except Exception:
            pass
    return {}


def save_cache(path, data):
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(data, f)
    os.replace(tmp, path)


def _extract_next_link(link_header):
    if not link_header:
        return None
    m = NEXT_LINK_RE.search(link_header)
    return m.group(1) if m else None


def _request_json(session, url, params=None, timeout=30, max_tries=5):
    for i in range(1, max_tries + 1):
        try:
            r = session.get(url, params=params, timeout=timeout)
        except requests.RequestException as e:
            if i == max_tries:
                print(f"[WARN] Request error on {url}: {e}", file=sys.stderr)
                return None, None
            time.sleep(0.5 * i)
            continue

        if r.status_code == 200:
            try:
                return r.json(), r.headers
            except ValueError:
                print(f"[WARN] Invalid JSON on {url}", file=sys.stderr)
                return None, None

        if r.status_code in RETRY_HTTP and i < max_tries:
            time.sleep(0.5 * i)
            continue

        print(f"[WARN] UniProt request failed: HTTP {r.status_code} for {url}", file=sys.stderr)
        return None, None

    return None, None


def _iter_uniprot_results(session, query, size=500):
    url = UNIPROT_BASE
    params = {
        "query": query,
        "format": "json",
        "size": str(size),
        # IMPORTANT: no 'fields=accession' to keep secondaryAccessions
    }

    while url:
        data, headers = _request_json(session, url, params=params)
        if data is None:
            return

        for rec in data.get("results", []):
            yield rec

        url = _extract_next_link(headers.get("Link"))
        params = None  # next URL already has its params


def _cache_entry_to_set(entry):
    if isinstance(entry, dict):
        return set(entry.get("accessions", []))
    if isinstance(entry, list):
        return set(entry)
    return set()


def query_uniprot_ids_for_ensg(ensg, session, cache, cache_file, sleep=0.2, size=500, force_refresh=False):
    ensg = ensg.strip()
    if not ensg:
        return set()

    if (not force_refresh) and ensg in cache:
        return _cache_entry_to_set(cache[ensg])

    accs = set()
    queries = [
        f"(xref:Ensembl-{ensg}) AND (organism_id:9606)",
        f"(xref:{ensg}) AND (organism_id:9606)",
    ]

    for q in queries:
        n = 0
        before = len(accs)
        for rec in _iter_uniprot_results(session, q, size=size):
            n += 1
            pa = rec.get("primaryAccession")
            if pa:
                accs.add(pa.split("-")[0])

            for sa in (rec.get("secondaryAccessions") or []):
                if sa:
                    accs.add(sa.split("-")[0])

        print(f"[INFO] {ensg} | query results={n} | added={len(accs)-before}")

    cache[ensg] = {
        "accessions": sorted(accs),
        "updated_at": int(time.time()),
    }
    save_cache(cache_file, cache)
    time.sleep(sleep)
    return accs


def copy_msas_for_gene(ensg, uniprot_ids, msa_dir, gene_dir):
    ok = 0
    miss = 0
    exists = 0
    for acc in sorted(uniprot_ids):
        src = os.path.join(msa_dir, f"{acc}.fas")
        dst = os.path.join(gene_dir, f"{acc}.fas")
        if not os.path.isfile(src):
            print(f"[MISSING] {acc}: {src}")
            miss += 1
            continue
        if os.path.exists(dst):
            print(f"[EXISTS] {dst} (skip)")
            exists += 1
            continue
        try:
            shutil.copy2(src, dst)
            print(f"[COPIED] {src} -> {dst}")
            ok += 1
        except Exception as e:
            print(f"[ERROR] copy {src} -> {dst}: {e}", file=sys.stderr)
    return ok, miss, exists


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--micro-dir", default="/store/carrelbl/event_of_interest/1_19/")
    parser.add_argument("--msa-dir", default="/store/carrelbl/MSA/")
    parser.add_argument("--cache-file", default=CACHE_FILE)
    parser.add_argument("--size", type=int, default=500)
    parser.add_argument("--sleep", type=float, default=0.2)
    parser.add_argument("--force-refresh", action="store_true")
    args = parser.parse_args()

    micro_dir = args.micro_dir
    msa_dir = args.msa_dir

    if not os.path.isdir(micro_dir):
        sys.exit(f"[FATAL] MICRO_DIR introuvable: {micro_dir}")
    if not os.path.isdir(msa_dir):
        sys.exit(f"[FATAL] MSA_DIR introuvable: {msa_dir}")

    cache = load_cache(args.cache_file)

    session = requests.Session()
    session.headers.update({"User-Agent": "LCQB-fetch-uniprot/1.1 (+script)"})

    ensg_dirs = [
        d for d in os.listdir(micro_dir)
        if d.startswith("ENSG") and os.path.isdir(os.path.join(micro_dir, d))
    ]
    if not ensg_dirs:
        print("[INFO] Aucun sous-dossier ENSG* trouvé dans MICRO_DIR.", file=sys.stderr)

    total_ok = total_miss = total_exists = 0
    for ensg in sorted(ensg_dirs):
        gene_dir = os.path.join(micro_dir, ensg)
        uniprot_ids = query_uniprot_ids_for_ensg(
            ensg=ensg,
            session=session,
            cache=cache,
            cache_file=args.cache_file,
            sleep=args.sleep,
            size=args.size,
            force_refresh=args.force_refresh,
        )
        if not uniprot_ids:
            print(f"[SKIP] Aucun UniProt trouvé pour {ensg} (humain).")
            continue
        ok, miss, exists = copy_msas_for_gene(ensg, uniprot_ids, msa_dir, gene_dir)
        total_ok += ok
        total_miss += miss
        total_exists += exists

    print(f"\n[SUMMARY] Copied: {total_ok}, Existing: {total_exists}, Missing source: {total_miss}")


if __name__ == "__main__":
    main()
