import os
import sys
import subprocess
import shutil
import argparse
import tempfile

import csv
from pathlib import Path
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
import editdistance

from event_status import catch_crashes, reset, write_failure
from plot_big_msa import plot_msa_v2, d_aa_id, annotate_a3m_file_with_plot_identity

def write_unaligned_msa(gene_dir: Path, out_fasta: Path):
    # 1) load path_table
    path_table = list(csv.DictReader((gene_dir/"thoraxe/path_table.csv").open()))
    # 2) load s_exon sequences into a dict key=(GeneID,TranscriptIDCluster,ExonID)
    s_tab = {}
    with (gene_dir/"thoraxe/s_exon_table.csv").open() as f:
        for row in csv.DictReader(f):
            key = (row['GeneID'], row['TranscriptIDCluster'], row['S_exonID'])
            s_tab[key] = row['S_exon_Sequence']

    records = []
    for row in path_table:
        gid = row['GeneID']
        tid = row['TranscriptIDCluster']
        # build concatenated sequence
        seq = []
        for exon in row['Path'].split('/'):
            if exon in ('start','stop'): continue
            seq.append(s_tab.get((gid, tid, exon), 'N'*4))
        full = ''.join(seq)
        # create one SeqRecord per transcript
        records.append(SeqRecord(Seq(full),
                                 id=f"{gid}-{tid.replace('/','_')}",
                                 description=""))
    # 3) write all into one FASTA
    out_fasta.parent.mkdir(exist_ok=True, parents=True)
    SeqIO.write(records, out_fasta, "fasta")



def best_match_for_target(a3m_path: Path, thoraxe_fa: Path, max_candidates: int = None):
    """
    Compare la première séquence de a3m_path (sans gaps) aux séquences de thoraxe_fa.
    Ne garde que celles de même longueur, calcule editdistance, et choisit la plus proche.
    En cas d’égalité, priorise celles dont l’ID commence par 'ENSG'.
    Écrit aussi un CSV 'candidates_scores.csv' dans le répertoire de a3m_path,
    listant tous les candidats et leurs distances.
    """
    # 1) Lire la target
    a3m_seqs = list(SeqIO.parse(str(a3m_path), "fasta"))
    if not a3m_seqs:
        return None,None
    target = str(a3m_seqs[0].seq).replace("-", "")

    # 2) Lire thoraxe.fa
    all_rec = list(SeqIO.parse(str(thoraxe_fa), "fasta"))
    if max_candidates:
        all_rec = all_rec[:max_candidates]

    # 3) Filtrer sur même longueur
    cands = [r for r in all_rec if len(str(r.seq)) == len(target)]
    if not cands:
        print("cands none")
        return None,None

    # 4) Calculer les distances et garder les scores dans une liste
    scores = []
    for r in cands:
        seq = str(r.seq)
        d = editdistance.eval(target, seq)
        scores.append({
            "id":      r.id,
            "distance": d,
            "is_ENSG0": r.id.startswith("ENSG0")
        })

   

    # 5) Sauvegarder le tableau CSV dans le dossier de a3m_path
    out_dir = a3m_path.parent
    csv_path = out_dir / "candidates_scores.csv"
    with open(csv_path, "w", newline="") as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=["id","distance","is_ENSG0"])
        writer.writeheader()
        for row in scores:
            writer.writerow(row)

    # 6) Choix du query : COUVRE-FEU sur la distance d'edition (<= 30), avec
    #    preference a un candidat humain (ENSG0) parmi ceux assez proches.
    #    Au-dela de 30, meme le plus proche est ecarte -> le transcrit est skippe
    #    proprement (return None) au lieu de laisser une query trop divergente
    #    -- ex. non-humaine et loin -- casser l'aval en silence (exclusif_paths
    #    vide -> ALIGN_LABEL crash ignore).
    DIST_MAX = 35
    within = [r for r in scores if r["distance"] <= DIST_MAX]
    humans = [r for r in within if r["is_ENSG0"]]
    pool = humans if humans else within
    best = min(pool, key=lambda r: r["distance"]) if pool else None

    if not best:
        closest = min(scores, key=lambda r: r["distance"]) if scores else None
        print(f"[SKIP] aucun candidat query <= distance {DIST_MAX} "
              f"(plus proche: {closest['id'] if closest else 'NA'} "
              f"d={closest['distance'] if closest else 'NA'}) -> transcrit ecarte")
        return None,None

    # 7) Extraire GeneID et TranscriptID
    try:
        gene, tx = best["id"].split("-", 1)
    except ValueError:
        gene, tx = best["id"], ""
    return gene, tx


def generate_a3m_plot(a3m_path: Path):
    """Render a coverage plot next to the A3M alignment."""
    if not a3m_path.exists():
        return
    annotate_a3m_file_with_plot_identity(a3m_path)
    output_path = a3m_path.with_suffix(".jpg")
    plot_title = "/".join(a3m_path.parent.parts[-3:])
    try:
        plot_msa_v2(str(a3m_path), d_aa_id, str(output_path), plot_title, sort_lines=True, dpi=150)
    except Exception as exc:
        print(f"Failed to render plot for {a3m_path}: {exc}")


def post_process_a3m_outputs(msa_root: Path):
    """Annotate and plot every 0.a3m located under msa_root."""
    if not msa_root.exists():
        return
    for a3m_file in msa_root.rglob("0.a3m"):
        generate_a3m_plot(a3m_file)


def get_transcripts_from_ases(ases_txt):
    # Lire le fichier ases.txt et extraire les transcrits
    canonical_transcript = None
    alternative_transcript = None

    with open(ases_txt, 'r') as file:
        for line in file:
            if line.startswith("transcritID_CAN :"):
                canonical_transcript = line.split(":")[1].strip()
            elif line.startswith("transcritID_ALT :"):
                alternative_transcript = line.split(":")[1].strip()

    return canonical_transcript, alternative_transcript


def write_msa_input_error(error_path: Path, message: str):
    error_path.parent.mkdir(parents=True, exist_ok=True)
    with open(error_path, "w") as handle:
        handle.write(message.rstrip() + "\n")
    code = "QUERY_NOT_IN_ESG" if "any thoraxe sequence" in message else "BAD_INPUT_MSA"
    write_failure(error_path.parent, "transcripts", code, message)


def find_alignment_input(msa_input_path: str, gene_name: str):
    if not msa_input_path:
        return None

    source = Path(msa_input_path)
    if not source.is_dir():
        return None

    # Strict mode: msa_input_path must directly be the gene folder (e.g. .../ENSG...).
    if source.name != gene_name:
        return None

    # Prefer FASTA inputs that are converted to A3M later. Keep search at folder root only.
    patterns = ("*.fas", "*.fasta", "*.fa", "*.a3m")
    for pattern in patterns:
        candidates = sorted(p for p in source.glob(pattern) if p.name != "thoraxe.fa")
        if candidates:
            return candidates[0]
    return None


def convert_alignment_to_a3m(input_path: Path, output_a3m: Path):
    output_a3m.parent.mkdir(parents=True, exist_ok=True)
    if input_path.suffix.lower() == ".a3m":
        shutil.copy2(input_path, output_a3m)
        return

    with open(input_path) as f_in, open(output_a3m, "w") as f_out:
        for line in f_in:
            if line.startswith(">"):
                f_out.write(line)
            else:
                f_out.write(line.strip().upper() + "\n")


def rewrite_canonical_transcript_in_ases(ases_txt: Path, gene_id: str, transcript_id: str):
    transcript_slash = transcript_id.replace("_", "/")
    with open(ases_txt, "r") as handle:
        lines = handle.readlines()

    _keep_header = ("CanonicalPath:", "AlternativePath:", "CAN :", "ALT :")

    header_lines = [l for l in lines if any(l.startswith(p) for p in _keep_header)]

    with open(ases_txt, "w") as handle:
        for l in header_lines:
            handle.write(l)
        handle.write(f"\nCanonicalPathGenes: {gene_id}\n")
        handle.write(f"\ntranscritID_CAN : {transcript_slash}\n")





def main(gene_name, base_dir, output_dir,shire_dir,event_type, event_id=None, alt_id=None, can_id=None, can_sequence=None, alt_sequence=None, msa_input_path=None, len_max=None, locus=None, species_locus=None):

    gene_dir = os.path.join(output_dir, gene_name)
    output = os.path.join(gene_dir,shire_dir)
    results_dir1 = os.path.join(output, 'fastas_for_query')
    msa_results_dir = os.path.join(output, 'msas_input')

    # Ensure directories exist
    os.makedirs(results_dir1, exist_ok=True)
    os.makedirs(msa_results_dir, exist_ok=True)

    error_path = Path(os.path.join(output, 'error.txt'))
    reset(output)
    catch_crashes(output, "transcripts")
   

    print(f"Generating ases.txt for gene {gene_name}")

    # Step 1: Generate ases.txt
    ases_generation_cmd = [
        'python3',
        os.path.join(base_dir, 'get_transcripts_uniq_path.py'),
        gene_dir,
        output,
        gene_name, 
        event_type

    ]
    if event_id:
        ases_generation_cmd.extend(['--event', event_id])
    if len_max :
        ases_generation_cmd.extend(['--len_max_consensus', str(len_max)])
    if alt_id:
        ases_generation_cmd.extend(['--alt_id', alt_id])
    if can_id:
        ases_generation_cmd.extend(['--can_id', can_id])
    if can_sequence:
        ases_generation_cmd.extend(['--can_sequence', can_sequence])
    if alt_sequence:
        ases_generation_cmd.extend(['--alt_sequence', alt_sequence])
    if locus :
        if species_locus : 
            ases_generation_cmd.extend(['--locus', locus])
            ases_generation_cmd.extend(['--species_locus', species_locus])
            
        else :
            print("locus and species are required for generating ases.txt")


    result = subprocess.run(ases_generation_cmd, capture_output=True, text=True)

    if result.returncode != 0:
        print("Error generating ases.txt:")
        print(result.stderr)
        write_msa_input_error(error_path, "Error generating ases.txt: " + (result.stderr or "").strip())
        sys.exit(1)
    else:
        print(result.stdout)
        print("ases.txt generated successfully.")

    ases_txt = os.path.join(output, 'ases.txt')

    # Step 2: Extract canonical and alternative transcripts
    canonical_transcript, alternative_transcript = get_transcripts_from_ases(ases_txt)
  
    

    if msa_input_path:
        print("MSA input path mode selected")

        # Start from a clean layout so downstream only sees can/alt folders.
        if os.path.exists(results_dir1):
            shutil.rmtree(results_dir1)
        if os.path.exists(msa_results_dir):
            shutil.rmtree(msa_results_dir)
        os.makedirs(results_dir1, exist_ok=True)
        os.makedirs(msa_results_dir, exist_ok=True)

        thoraxe_fa = Path(results_dir1) / "thoraxe.fa"
        write_unaligned_msa(Path(gene_dir), thoraxe_fa)

        selected_input = find_alignment_input(msa_input_path, gene_name)
        if selected_input is None:
            write_msa_input_error(
                error_path,
                (
                    f"No input alignment file found from msa_input_path={msa_input_path}. "
                    f"Expected a gene folder named '{gene_name}' containing *.fas/*.fasta/*.fa/*.a3m at its root."
                ),
            )
            sys.exit(1)
        print(f"Using input alignment file: {selected_input}")

        query_dir = Path(results_dir1) / "can"
        query_a3m = query_dir / "0.a3m"
        convert_alignment_to_a3m(selected_input, query_a3m)

        geneID, transcriptID = best_match_for_target(query_a3m, thoraxe_fa)
        if geneID is None or transcriptID is None:
            write_msa_input_error(
                error_path,
                "Input alignment does not match any thoraxe sequence",
            )
            sys.exit(1)

        transcript_slash = transcriptID.replace("_", "/")
        can_dir = Path(msa_results_dir) / "can"
        can_dir.mkdir(parents=True, exist_ok=True)
        final_a3m_path = can_dir / "0.a3m"
        shutil.copy2(query_a3m, final_a3m_path)
        with open(can_dir / "info.txt", "w") as handle:
            handle.write(f"GeneID: {geneID}\n")
            handle.write(f"TranscriptID: {transcript_slash}\n")

        if event_type == "cassette":
            canonical_path = None
            alternative_path = None
            with open(ases_txt, "r") as handle:
                for line in handle:
                    if line.startswith("CanonicalPath:"):
                        canonical_path = line.split(":", 1)[1].strip()
                    elif line.startswith("AlternativePath:"):
                        alternative_path = line.split(":", 1)[1].strip()

            path_table_csv = Path(gene_dir) / "thoraxe" / "path_table.csv"
            with open(path_table_csv, newline="") as csvfile:
                reader = csv.DictReader(csvfile)
                target_row = next(
                    (
                        row
                        for row in reader
                        if row["GeneID"] == geneID and row["TranscriptIDCluster"] == transcript_slash
                    ),
                    None,
                )

            if target_row is None:
                write_msa_input_error(
                    error_path,
                    "Best-match transcript is absent from path_table.csv",
                )
                sys.exit(1)

            matched_path = target_row["Path"]
            if canonical_path and canonical_path in matched_path:
                print(f"Canonical path {canonical_path} found in {matched_path}")
            elif alternative_path and alternative_path in matched_path:
                write_msa_input_error(
                    error_path,
                    "Input alignment matches the alternative path; cassette exon is not included in CAN",
                )
                sys.exit(1)
            elif canonical_path or alternative_path:
                write_msa_input_error(
                    error_path,
                    "Input alignment does not match canonical/alternative cassette paths",
                )
                sys.exit(1)

            rewrite_canonical_transcript_in_ases(Path(ases_txt), geneID, transcriptID)
        else:
            print("Mutually exclusive mode with msa_input_path: best-match transcript is stored in label can.")

    else:
        def pick_cluster(cluster_field, transcript_hint=None):
            if not cluster_field:
                return None
            candidates = [c.strip() for c in cluster_field.split("|") if c.strip()]
            if not candidates:
                return None
            if transcript_hint:
                hint = transcript_hint.strip()
                for candidate in candidates:
                    members = [t.strip() for t in candidate.split("/") if t.strip()]
                    if hint == candidate or hint in members:
                        return candidate
            return candidates[0]

        if event_type == "cassette":
            can_target = pick_cluster(canonical_transcript, can_id)
            if not can_target:
                print("Unable to resolve canonical transcript from ases.txt for cassette mode.")
                write_msa_input_error(
                    error_path,
                    "Unable to resolve canonical transcript from ases.txt for cassette mode.")
                sys.exit(1)
            labeled_targets = {"can": can_target}
        elif event_type == "mut_exclusive":
            can_target = pick_cluster(canonical_transcript, can_id)
            alt_target = pick_cluster(alternative_transcript, alt_id)
            if not can_target or not alt_target:
                print("Unable to resolve canonical/alternative transcripts from ases.txt for mut_exclusive mode.")
                print(f"canonical_transcript={canonical_transcript!r}")
                print(f"alternative_transcript={alternative_transcript!r}")
                write_msa_input_error(
                    error_path,
                    "Unable to resolve canonical/alternative transcripts from ases.txt for "
                    f"mut_exclusive mode. canonical_transcript={canonical_transcript!r} "
                    f"alternative_transcript={alternative_transcript!r}")
                sys.exit(1)
            labeled_targets = {"can": can_target, "alt": alt_target}
        else:
            print(f"Unsupported event_type={event_type!r}")
            write_msa_input_error(error_path, f"Unsupported event_type={event_type!r}")
            sys.exit(1)

        print(f"Labeled transcript targets: {labeled_targets}")

        # Start from a clean layout so downstream only sees can/alt folders.
        if os.path.exists(results_dir1):
            shutil.rmtree(results_dir1)
        if os.path.exists(msa_results_dir):
            shutil.rmtree(msa_results_dir)
        os.makedirs(results_dir1, exist_ok=True)
        os.makedirs(msa_results_dir, exist_ok=True)

        for label, target in labeled_targets.items():
            label_query_dir = os.path.join(results_dir1, label)
            os.makedirs(label_query_dir, exist_ok=True)

            with tempfile.TemporaryDirectory(prefix=f"shire_fasta_{label}_") as tmpdir:
                fasta_generation_cmd = [
                    'python3',
                    os.path.join(base_dir, 'Fasta_for_a3m.py'),
                    gene_dir,
                    tmpdir,
                    target,
                ]
                result = subprocess.run(fasta_generation_cmd, capture_output=True, text=True)
                print(result.stdout)
                print(result.stderr)
                if result.returncode != 0:
                    print("Error generating FASTA files:")
                    print(result.stderr)
                    write_msa_input_error(
                        error_path,
                        "Error generating FASTA files: " + (result.stderr or "").strip())
                    sys.exit(1)

                generated_fastas = sorted(Path(tmpdir).rglob("transcript.fasta"))
                if not generated_fastas:
                    print(f"No transcript.fasta generated for label={label}, target={target}")
                    write_msa_input_error(
                        error_path,
                        f"No transcript.fasta generated for label={label}, target={target}")
                    sys.exit(1)

                selected_fasta = generated_fastas[0]
                selected_info = selected_fasta.with_name("info.txt")

                query_fasta = os.path.join(label_query_dir, "transcript.fasta")
                query_info = os.path.join(label_query_dir, "info.txt")
                shutil.copy2(selected_fasta, query_fasta)
                if selected_info.exists():
                    shutil.copy2(selected_info, query_info)
                else:
                    with open(query_info, "w") as f:
                        f.write(f"GeneID: {gene_name}\n")
                        f.write(f"TranscriptID: {target}\n")

                print(f"Prepared labeled query FASTA: {query_fasta}")

        # The homologue search happens outside Shire: these FASTAs are what the
        # user feeds to ColabFold (or any other tool), and the resulting
        # alignments come back through --msa_can/--msa_alt. Create the
        # destination folders so the expected layout is explicit.
        for label in labeled_targets:
            os.makedirs(os.path.join(msa_results_dir, label), exist_ok=True)
        print("Query FASTAs prepared. Build one MSA per query, then pass them back "
              "with --msa_can/--msa_alt.")

    post_process_a3m_outputs(Path(msa_results_dir))

    return

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Pipeline for generate datasets.")
    parser.add_argument("--gene", help="Name of the gene to process.")
    parser.add_argument("--base_dir", help="Base directory containing the scripts.")
    parser.add_argument("--output_dir", help="Output directory for output files.")
    parser.add_argument("--shire_dir", help="Base directory containing the genes dir thoraxe.")
    parser.add_argument("--event_type",help="type of splicing event : cassette, mut_exclusive ")
    parser.add_argument("--event_id", help="Optional: Event line.", default=None)
    parser.add_argument("--alt_id", help="Optional: Alternative transcript ID.", default=None)
    parser.add_argument("--can_id", help="Optional: Canonical transcript ID.", default=None)
    parser.add_argument("--can_sequence", help="Optional: Canonical transcript sequence.", default=None)
    parser.add_argument("--alt_sequence", help="Optional: Alternative transcript sequence.", default=None)
    parser.add_argument("--len_max", help="Optional: Maximum length for consensus sequences.", type=int, default=None)
    parser.add_argument("--locus", help="Optional: locus of the gene.", default=None)
    parser.add_argument("-species_locus", help= "Optional: species of the gene locus for generating ases.txt (required if --locus is provided).", default="homo_sapiens")

    parser.add_argument(
        "--msa_input_path",
        help="Optional path to input FASTA/A3M (or directory) used as alignment input.",
        default=None,
    )

  
    args = parser.parse_args()

    # Guess query locus
    print("Event ID:", args.event_id)
    if args.event_id and args.event_id.startswith("BtaEX"):
        print("Species guessed by event_id : bos_taurus")
        species_locus = "bos_taurus"
    elif args.event_id and args.event_id.startswith("HsaEX"):
        print("Species guessed by event_id : homo_sapiens")
        species_locus = "homo_sapiens"
    elif args.event_id and args.event_id.startswith("MmuEX"):
        print("Species guessed by event_id : mus_musculus")
        species_locus = "mus_musculus"

    else : 
        species_locus = args.species_locus

    print(args.can_sequence)
    main(
        args.gene,
        args.base_dir,
        args.output_dir,
        args.shire_dir,
        args.event_type,
        args.event_id,
        args.alt_id,
        args.can_id,
        args.can_sequence,
        args.alt_sequence,
        args.msa_input_path,
        args.len_max,
        args.locus,
        species_locus,
    )
