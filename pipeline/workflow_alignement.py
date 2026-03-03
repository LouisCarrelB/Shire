#!/usr/bin/env python3

import os
import sys
import subprocess
import shutil 
import argparse







def main(gene_name, base_dir,output_dir,shire_dir,event_type,filter_cassette, extand=False):
    # Définir les répertoires de base
    gene_dir = os.path.join(output_dir, gene_name)
    output = os.path.join(gene_dir,shire_dir)
    a3m_results_dir = os.path.join(output, 'msas_input')

    # Parcourir chaque sous-dossier de msa_results
    for root, dirs, files in os.walk(a3m_results_dir):
        for dir in dirs:
            subdir_path = os.path.join(root, dir)
            info_file = os.path.join(subdir_path, 'info.txt')
            # Vérifier l'existence du fichier info.txt
            if os.path.exists(info_file):
                # Lire le fichier info.txt pour obtenir le geneID et transcript_id
                with open(info_file, 'r') as f:
                    lines = f.readlines()  # Lire toutes les lignes
                    gene_id_query = None
                    transcript_id = None
                    for line in lines:
                        if line.startswith("GeneID:"):
                            gene_id_query = line.split(":")[1].strip()  # Extraire le geneID
                        elif line.startswith("TranscriptID:"):
                            transcript_id = line.split(":")[1].strip()  # Extraire le transcriptID

                # Chercher le fichier .a3m correspondant dans le même répertoire
                a3m_file = None
                for file in os.listdir(subdir_path):
                    if file.endswith('0.a3m'):
                        a3m_file = os.path.join(subdir_path, file)
                        break

                if a3m_file is None:
                    print(f"No .a3m file found in {subdir_path}")
                    continue



                
              
                Alignement_cmd = [
                    'python3',
                    os.path.join(base_dir, 'Alignement_ESG.py'),
                    gene_name,
                    transcript_id,
                    a3m_file,
                    gene_id_query,
                    output_dir,
                    shire_dir,
                    "--event_type",event_type,
                    "--filter_cassette", str(filter_cassette)
                ]
                if extand:
                    Alignement_cmd.append("--extand")
                
                print(f"Preparing to run Alignement_ESG.py for {transcript_id} with {a3m_file}")
                print(Alignement_cmd)

              
                
           
                print(f"Running Alignement_ESG.py for {transcript_id} with {a3m_file}")
                result = subprocess.run(Alignement_cmd, capture_output=True, text=True)
                print(result)
                print(result.stderr)
                print(result.stdout)
   
                #if result.returncode != 0:
                #    print(f"Error running Alignement_ESG.py for {transcript_id}:")
                 #   print(result.stderr)
                #    print(result.stdout)  
                #else:
          
                  #  print(f"Successfully processed {transcript_id}")
                      
                      

   
              

if __name__ == '__main__':

    parser = argparse.ArgumentParser(description="Pipeline for alignement MSAs to ESG.")
    parser.add_argument("--gene", help="Name of the gene to process.")
    parser.add_argument("--base_dir", help="Base directory containing the scripts.")
    parser.add_argument("--output_dir", help="Output directory for output files.")
    parser.add_argument("--shire_dir", help="Base directory for output files.")
    parser.add_argument("--event_type",help="type of splicing event : cassette, mut_exclusive ")
    #optional float (default 1.3)
    parser.add_argument("--filter_cassette", type=float, default=0.0, help="Filter threshold for cassette events (default: 1.3).")
    parser.add_argument("--extand", help="Extand the event region with neighbor exons", action='store_true')


    args = parser.parse_args()

    gene_name = args.gene
    base_dir = args.base_dir
    output_dir = args.output_dir

    
    print("extand:", args.extand)


    main(gene_name, base_dir, output_dir, args.shire_dir, args.event_type,filter_cassette=args.filter_cassette, extand=args.extand)