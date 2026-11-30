#!/usr/bin/env python3
"""
Construit une base sqlite  accession -> (species, taxid)  à partir des fichiers
de headers UniRef/envdb de ColabFold (locaux).

Source : /scratch/.cache/colabfold/{uniref30_2302_h.tsv, colabfold_envdb_202108_h.tsv}
  ligne :  <internalID>\t UniRef100_<AC> <desc> n=N Tax=<species> TaxID=<id> RepID=...

Clé stockée = <AC> SANS le préfixe "UniRef100_" (= ce que extract_id() renvoie).
Sortie sqlite : table tax(ac PRIMARY KEY, species, taxid).
Chemin = $UNIREF_SPECIES_DB.
"""
import os
import sqlite3
import subprocess
import sys

# Dossier des bases ColabFold (celui passe a colabfold_search).
CACHE = os.environ.get("COLABFOLD_DB", "/scratch/.cache/colabfold")
H_FILES = [
    f"{CACHE}/uniref30_2302_h.tsv",
    f"{CACHE}/colabfold_envdb_202108_h.tsv",
]
OUT_DB = os.environ.get("UNIREF_SPECIES_DB", "")

AWK = r'''
{
  line=$0
  if (match(line, /UniRef100_[^ \t]+/)) { ac = substr(line, RSTART+10, RLENGTH-10) } else { next }
  if (match(line, /Tax=.*TaxID=[0-9]+/)) {
    seg = substr(line, RSTART, RLENGTH); sub(/^Tax=/, "", seg)
    taxid = seg; sub(/^.*TaxID=/, "", taxid)
    sp = seg; sub(/ +TaxID=[0-9]+$/, "", sp)
    if (ac != "" && sp != "") print ac "\t" sp "\t" taxid
  }
}
'''


def main():
    if not OUT_DB:
        sys.exit("[ERROR] set UNIREF_SPECIES_DB to the sqlite file to create, "
                 "e.g. export UNIREF_SPECIES_DB=$PWD/uniref_species.sqlite")

    os.makedirs(os.path.dirname(OUT_DB), exist_ok=True)
    if os.path.exists(OUT_DB):
        print(f"[WARN] {OUT_DB} existe déjà — suppression pour rebuild.")
        os.remove(OUT_DB)

    conn = sqlite3.connect(OUT_DB)
    conn.execute("PRAGMA journal_mode=OFF")
    conn.execute("PRAGMA synchronous=OFF")
    conn.execute("CREATE TABLE tax (ac TEXT PRIMARY KEY, species TEXT, taxid TEXT)")

    total = 0
    for h in H_FILES:
        if not os.path.isfile(h):
            print(f"[WARN] header file absent, ignoré : {h}")
            continue
        print(f"[INFO] parsing {h} ...", flush=True)
        proc = subprocess.Popen(["awk", AWK, h], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
        batch = []
        n = 0
        for line in proc.stdout:
            parts = line.rstrip("\n").split("\t")
            if len(parts) != 3:
                continue
            batch.append(parts)
            if len(batch) >= 100_000:
                conn.executemany("INSERT OR IGNORE INTO tax (ac, species, taxid) VALUES (?,?,?)", batch)
                n += len(batch); batch.clear()
        if batch:
            conn.executemany("INSERT OR IGNORE INTO tax (ac, species, taxid) VALUES (?,?,?)", batch)
            n += len(batch)
        proc.wait()
        conn.commit()
        print(f"[INFO]   {n} lignes insérées depuis {os.path.basename(h)}", flush=True)
        total += n

    cnt = conn.execute("SELECT COUNT(*) FROM tax").fetchone()[0]
    conn.close()
    print(f"[OK] base écrite : {OUT_DB}  ({cnt} accessions uniques, {total} lignes lues)")


if __name__ == "__main__":
    sys.exit(main())
