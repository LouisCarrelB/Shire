import os
import sys
import subprocess
import shutil
import argparse

import csv
from pathlib import Path
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
import editdistance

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
            if exon in ('start','stop') or exon.startswith('0_'): continue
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

    # 6) Trouver le meilleur candidat
    best = None
    bestd = None
    for row in scores:
        d = row["distance"]
        is_e = row["is_ENSG0"]
        if bestd is None \
          or d < bestd \
          or (d == bestd and is_e and not best["id"].startswith("ENSG0")):
            bestd = d
            best = row

    if not best:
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





def main(gene_name, base_dir, output_dir,shire_dir,event_type, event_id=None, alt_id=None, can_id=None, can_sequence=None, alt_sequence=None, omic_msa=None, len_max=None, locus=None, species_locus=None):

    gene_dir = os.path.join(output_dir, gene_name)
    output = os.path.join(gene_dir,shire_dir)
    results_dir1 = os.path.join(output, 'fastas_for_query')
    msa_results_dir = os.path.join(output, 'msas_input')

    # Ensure directories exist
    os.makedirs(results_dir1, exist_ok=True)
    os.makedirs(msa_results_dir, exist_ok=True)

    #if omic_msa_error exist we remove it
    omic_msa_error_path = os.path.join(output, 'Omic_MSA_error.txt')
    if os.path.exists(omic_msa_error_path):
        os.remove(omic_msa_error_path)
   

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
        sys.exit(1)
    else:
        print(result.stdout)
        print("ases.txt generated successfully.")

    ases_txt = os.path.join(output, 'ases.txt')

    # Step 2: Extract canonical and alternative transcripts
    canonical_transcript, alternative_transcript = get_transcripts_from_ases(ases_txt)
  
    

#############
### OMIC MSA#
#############



    if omic_msa :
        print("Omic msa choosen")


### CASSETTE 
        if event_type == "cassette" :
            print("Cassette for OMIC MSA")
            
            write_unaligned_msa(Path(gene_dir), Path(gene_dir)/"thoraxe.fa")
           
            found_fasta = False                       

            for root, dirs, files in os.walk(gene_dir):
                for file in files:
                    if file.endswith(".fas"):
                 
                        found_fasta = True           
                        fasta_file = os.path.join(root, file)
                        new_fasta_file = os.path.join(root, "0.a3m")

                        with open(fasta_file) as f_in, open(new_fasta_file, "w") as f_out:
                            for line in f_in:
                                if line.startswith(">"):
                                    f_out.write(line)
                                else:
                                    f_out.write(line.strip().upper() + "\n")
 
            if not found_fasta:
                with open(os.path.join(output, "Omic_MSA_error.txt"), "w") as f:
                    f.write("No .fas file found in the query directory\n")        
            geneID, transcriptID = best_match_for_target(Path(gene_dir)/"0.a3m", Path(gene_dir)/"thoraxe.fa") 

            
            # move 0.a3m in the directory 'output'/input_MSA/geneID/transcriptID
            if geneID is None or transcriptID is None:
                print("No matching geneID and transcriptID found.")
                with open(os.path.join(output, 'Omic_MSA_error.txt'), 'w') as f:
                    f.write("a3m does not matching good with any thoraxe sequences\n")
                sys.exit(1)
            
            if len(transcriptID) > 100 :
                print("TranscriptID is too long, truncating to 255 characters.")
                transcriptID_shorten = transcriptID[:100]
            else :
                transcriptID_shorten = transcriptID

            New_a3m_path = os.path.join(msa_results_dir, geneID, transcriptID_shorten)
            os.makedirs(New_a3m_path, exist_ok=True)
            final_a3m_path = Path(New_a3m_path) / '0.a3m'
            shutil.move(os.path.join(gene_dir, '0.a3m'), final_a3m_path)
            annotate_a3m_file_with_plot_identity(final_a3m_path)
            generate_a3m_plot(final_a3m_path)
            # add info.txt in the directory
            info_file = os.path.join(msa_results_dir, geneID, transcriptID_shorten, 'info.txt')

            with open(ases_txt, "r") as f:
                for line in f:
                    if line.startswith("CanonicalPath:"):
                        canonical_path = line.split(":", 1)[1].strip()
                    elif line.startswith("AlternativePath:"):
                        alternative_path = line.split(":", 1)[1].strip()

            # if both are empty check line check in transcritID_CAN and transcritID_ALT if transcriptID is in it eg : transcritID_CAN : ENST00000525676 | ENST00000863272 | ENST00000323180/ENST00000690620/ENST00000863281/ENST00000863282/ENST00000939558/ENST00000960622
          
            if not canonical_path and not alternative_path:
                print("Both canonical and alternative paths are empty, checking transcritID_CAN and transcritID_ALT")
                with open(ases_txt, "r") as f:
                    for line in f :
                   
                        if line.startswith("transcritID_CAN :"):
                            can_ids = line.split(":", 1)[1].strip().split("|")
                            print(can_ids)
                            print(transcriptID.replace("_", "/"))
                            if transcriptID.replace("_", "/") in [cid.strip() for cid in can_ids]:
                                print(f"TranscriptID {transcriptID} found in transcritID_CAN")
                                with open(info_file, 'w') as f:
                                    f.write(f"GeneID: {geneID}\n")
                                    f.write(f"TranscriptID: {transcriptID.replace('_', '/')}\n")
                            else :  
                                print(f"TranscriptID {transcriptID} not found in transcritID_CAN")
                                with open(os.path.join(output, 'Omic_MSA_error.txt'), 'w') as f:
                                    f.write("The OMIC MSA query do not contain the cassette exon\n")
                                sys.exit(1)

            
            else : 
                with open(info_file, 'w') as f:
                    f.write(f"GeneID: {geneID}\n")
                    f.write(f"TranscriptID: {transcriptID}\n")

            
            path_table_csv = Path(gene_dir) / "thoraxe" / "path_table.csv"
            with open(path_table_csv, newline='') as csvfile:
                reader = csv.DictReader(csvfile)
                # on cherche la ligne cible (au moment de chercher TranscriptIDCluster on remplace les "-" par des "/"
                target_row = next((row for row in reader if row["GeneID"] == geneID and row["TranscriptIDCluster"] == transcriptID.replace("_", "/")), None)
            #Path of the Omic_MSA query
            path = target_row["Path"]
            

            if canonical_path in path:
                print(f"Canonical path {canonical_path} found in {path}")
            else : 
                print(f"Canonical path {canonical_path} not found in {path}")
                if alternative_path in path:
                    print(f"Alternative path {alternative_path} found in {path}")
                    with open(os.path.join(output, 'Omic_MSA_error.txt'), 'w') as f:
                        f.write("The OMIC MSA query do not contain the cassette exon\n")
                       
                    sys.exit(1)
                else :
                    print(f"Alternative path {alternative_path} not found in {path}")
                    print("No matching path found in the target row.")
                    #create a file Omic_MSA_without_cassette.txt
                    with open(os.path.join(output, 'Omic_MSA_error.txt'), 'w') as f:
                        f.write("The OMIC MSA query do not contain the cassette exon\n")
                       
                    sys.exit(1)                 
            with open(info_file, 'w') as f:
                f.write(f"GeneID: {geneID}\n")
                f.write(f"TranscriptID: {transcriptID.replace('_', '/')}\n")
            ases_txt = os.path.join(output, 'ases.txt')             
            with open(ases_txt, 'r') as f:
                lines = f.readlines()
            # 2) réécrire en remplaçant les deux champs   
            with open(ases_txt, 'w') as f:
                for line in lines:
                    if line.startswith("CanonicalPathGenes:"):
                        f.write(f"CanonicalPathGenes: {geneID}\n")
                    elif line.lower().startswith("transcritid_can"):
                        # on gère la casse « transcritID_CAN : »
                        f.write(f"transcritID_CAN : {transcriptID.replace('_', '/')}\n")
                    else:
                  
                        f.write(line)
 

### MUT EXCLUSIF 

        if event_type == "mut_exclusive":
            print("Mutually exclusive event with OMIC MSA")
            # 1) Génération de thoraxe.fa et conversion de .fas → 0.a3m
            write_unaligned_msa(Path(gene_dir), Path(gene_dir)/"thoraxe.fa")
            found_fasta = False
            for root, dirs, files in os.walk(gene_dir):
                for fname in files:
                    if fname.endswith(".fas"):
                        found_fasta = True
                        in_f = Path(root)/fname
                        out = Path(root)/"0.a3m"
                        with open(in_f) as fi, open(out, "w") as fo:
                            for line in fi:
                                if line.startswith(">"):
                                    fo.write(line)
                                else:
                                    fo.write(line.strip().upper()+"\n")
            if not found_fasta:
                with open(Path(output)/"Omic_MSA_error.txt","w") as fe:
                    fe.write("No .fas file found in the query directory\n")
                sys.exit(1)

            # 2) Best‐match contre thoraxe.fa
            geneID, transcriptID = best_match_for_target(
                Path(gene_dir)/"0.a3m",
                Path(gene_dir)/"thoraxe.fa"
            )
            if geneID is None or transcriptID is None or not geneID.startswith("ENSG0"):
                with open(Path(output)/"Omic_MSA_error.txt","w") as fe:
                    fe.write("Invalid geneID/transcriptID (must start with ENSG0)\n")
                sys.exit(1)

            # 3) Lecture des chemins canoniques et alternatifs depuis ases.txt
            canonical_path = alternative_path = None
            with open(ases_txt) as fa:
                for line in fa:
                    if line.startswith("CanonicalPath:"):
                        canonical_path = line.split(":",1)[1].strip()
                    elif line.startswith("AlternativePath:"):
                        alternative_path = line.split(":",1)[1].strip()

            # 4) Recherche des TranscriptIDCluster canoniques et alternatifs
            path_table = Path(gene_dir)/"thoraxe"/"path_table.csv"
            canonical_tid = alt_tid = None
            with open(path_table, newline="") as csvf:
                reader = csv.DictReader(csvf)
                for row in reader:
                    if row["GeneID"] != geneID:
                        continue
                    if row["Path"] == canonical_path:
                        canonical_tid = row["TranscriptIDCluster"]
                    elif row["Path"] == alternative_path:
                        alt_tid = row["TranscriptIDCluster"]
            if not canonical_tid or not alt_tid:
                raise RuntimeError("Impossible to find both canonical and alternative in path_table.csv")

            # 5) Préparation des répertoires de sortie
            if len(canonical_tid) > 100 :
                print("Canonical TranscriptIDCluster is too long, truncating to 255 characters.")
                canonical_tid_path = canonical_tid[:100]
            else :
                canonical_tid_path = canonical_tid
            if len(alt_tid) > 100 :
                print("Alternative TranscriptIDCluster is too long, truncating to 255 characters.")
                alt_tid_path = alt_tid[:100]
            else :
                alt_tid_path = alt_tid
            

            can_dir = Path(msa_results_dir)/geneID/canonical_tid_path.replace("/", "_")
            alt_dir = Path(msa_results_dir)/geneID/alt_tid_path.replace("/", "_")
            can_dir.mkdir(parents=True, exist_ok=True)
            alt_dir.mkdir(parents=True, exist_ok=True)

            src = Path(gene_dir)/"0.a3m"
            cluster = transcriptID.replace("_","/")
            # 6) Selon si c'est le canonique ou l'alternatif
            if cluster == canonical_tid:
                print("→ Found canonical transcript")
                dest = can_dir/"0.a3m"
                shutil.move(str(src), str(dest))
                annotate_a3m_file_with_plot_identity(dest)
                generate_a3m_plot(dest)
                # créer un fichier vide pour l'alternatif
                (alt_dir/"0.a3m").write_text("")
                info_dir = can_dir
            elif cluster == alt_tid:
                print("→ Found alternative transcript")
                dest = alt_dir/"0.a3m"
                shutil.move(str(src), str(dest))
                annotate_a3m_file_with_plot_identity(dest)
                generate_a3m_plot(dest)
                (can_dir/"0.a3m").write_text("")
                info_dir = alt_dir
            else:
                with open(Path(output)/"Omic_MSA_error.txt","w") as fe:
                    fe.write("TranscriptID is neither canonical nor alternative\n")
                sys.exit(1)

            # 7) Écriture de info.txt dans le bon dossier
            with open(info_dir/"info.txt","w") as fi:
                fi.write(f"GeneID: {geneID}\n")
                fi.write(f"TranscriptID: {cluster}\n")
                    
############
#### CF ####
############

        
    else :

        if event_type == "cassette":
            print(f"Generating FASTA files for gene {gene_name} with transcripts {canonical_transcript}, the canonical transcript (cassette)")


            # If CAN_ID is given then we passby the conservation selection in the script Fasta_for_a3m.py
            if can_id :
                # Look if can_id is in the list of canonical transcripts
                if not canonical_transcript:
                    print("can_id provided but no canonical transcripts available to match")
                    sys.exit(1)
                can_list = [t.strip() for t in canonical_transcript.split("|") if t.strip()]
                if can_id in can_list:
                    canonical_transcript = can_id
                    print(f"can_id {can_id} found in the list of canonical transcripts")
                else:
                    print(f"can_id {can_id} not found in the list of canonical transcripts")
                    sys.exit(1)

            fasta_generation_cmd = [
                'python3',
                os.path.join(base_dir, 'Fasta_for_a3m.py'),
                gene_dir,
                results_dir1,
                canonical_transcript
            ]
            result = subprocess.run(fasta_generation_cmd, capture_output=True, text=True)

            print(result.stdout)
            print(result.stderr)
            if result.returncode != 0:
                print("Error generating FASTA files:")
                print(result.stderr)
                sys.exit(1)
            else:
                print("FASTA files generated successfully.")

        else :
        
            print(f"Generating FASTA files for gene {gene_name} with transcripts can : {canonical_transcript}, alt : {alternative_transcript}")
            fasta_generation_cmd = [
                'python3',
                os.path.join(base_dir, 'Fasta_for_a3m.py'),
                gene_dir,
                results_dir1,
                canonical_transcript,
                alternative_transcript
            ]
            result = subprocess.run(fasta_generation_cmd, capture_output=True, text=True)


            if result.returncode != 0:
                print("Error generating FASTA files:")
                print(result.stderr)
                sys.exit(1)
            else:
                print("FASTA files generated successfully.")

        # Step 4: Process each FASTA file with ColabFold
        print("Running ColabFold on generated FASTA files...")
        for root, dirs, files in os.walk(results_dir1):
            for file in files:
                if file.endswith('.fasta'):
                    fasta_file = os.path.join(root, file)
                    rel_path = os.path.relpath(root, results_dir1)
                    output_subdir = os.path.join(msa_results_dir, rel_path)
                    os.makedirs(output_subdir, exist_ok=True)

                    a3m_file = os.path.join(output_subdir, '0.a3m')
                    info_file_dest = os.path.join(output_subdir, 'info.txt')

                    if os.path.exists(a3m_file) and os.path.exists(info_file_dest):
                        print(f"'0.a3m' and 'info.txt' already exist in {output_subdir}, skipping.")
                        
                        continue

                    print(f"Processing {fasta_file}...")
                    colabfold_cmd = [
                        'bash',
                        os.path.join(base_dir, 'CF_MSAgeneration.sh'),
                        fasta_file,
                        output_subdir
                    ]
                    result = subprocess.run(colabfold_cmd, capture_output=True, text=True)
                    if result.returncode != 0:
                        print(f"Error processing {fasta_file}:")
                        print(result.stderr)
                    else:
                        print(f"Successfully processed {fasta_file}")

                    info_file = os.path.join(root, 'info.txt')
                    if os.path.exists(info_file):
                        shutil.copy(info_file, info_file_dest)
                        print(f"Copied info.txt to {output_subdir}")
                    else:
                        print(f"No info.txt found in {root}")
                else:
                    print(f"Skipping non-FASTA file: {file}")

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

    #Module pour OMIC_MSA
    parser.add_argument("--omic_msa", help = "Indicate if you want to use the OMIC_MSA module / défault false", action='store_true')

  
    args = parser.parse_args()

    # Guess query locus
    print("Event ID:", args.event_id)
    if  args.event_id.startswith("BtaEX"):
        print("Species guessed by event_id : bos_taurus")
        species_locus = "bos_taurus"
    elif args.event_id.startswith("HsaEX"):
        print("Species guessed by event_id : homo_sapiens")
        species_locus = "homo_sapiens"
    elif args.event_id.startswith("MmuEX"):
        print("Species guessed by event_id : mus_musculus")
        species_locus = "mus_musculus"

    else : 
        species_locus = args.species_locus

    print(args.can_sequence)
    main(args.gene, args.base_dir, args.output_dir, args.shire_dir, args.event_type, args.event_id, args.alt_id, args.can_id, args.can_sequence, args.alt_sequence,args.omic_msa, args.len_max, args.locus,species_locus)
