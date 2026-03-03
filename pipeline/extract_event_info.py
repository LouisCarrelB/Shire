import csv
import sys

if len(sys.argv) != 2:
    print("Usage: python extract_event_info.py <chunk.csv>")
    sys.exit(1)

input_file = sys.argv[1]

with open(input_file, newline='') as csvfile:
    reader = csv.DictReader(csvfile)
    for row in reader:
        gene = row.get("Ensembl_ID", "").strip()
        can_seq = row.get("prot_exon_seq", "").strip()
        event = row.get("event", "").strip()
        if gene and can_seq and event:
            print(f"{gene},{can_seq},{event}")