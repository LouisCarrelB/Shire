#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
  Modes:
    --start_from full|transcripts|align|dates
      - full / transcripts : TRANSCRIPTS -> (CF via Nextflow si !msa_input_path) -> ALIGN -> (REDISTRIB si mut_exclusive) -> (ANNOTATE_A3M + MSA_ENTROPY si run_noncritical) -> dates
      - align              : saute TRANSCRIPTS, fait juste checks dossier event -> ALIGN -> ...
      - dates              : saute tout, vérifie juste que les fichiers nécessaires existent -> DATE_A3M

    --run_noncritical true|false  (default true)
*/

params.subset         = params.subset         ?: null
params.table          = params.table          ?: null
params.mode           = params.mode           ?: null
params.base_dir       = params.base_dir       ?: projectDir
params.output_base    = params.output_base    ?: "${launchDir}/shire_results"
params.msa_input_path = params.msa_input_path ?: null
params.start_from     = params.start_from     ?: "full"
params.run_noncritical      = (params.run_noncritical == null ? true : params.run_noncritical)
params.all_path             = false
params.all_path_and_filter  = false
params.lvl_filter_del       = params.lvl_filter_del ?: 2
// Assignation CAN/ALT du pool (mut_exclusive) : vote par colonnes discriminantes
// (defaut) ou softmax historique. Les cinq seuils du vote sont reglables.
// Les defauts sont le reglage STRINGENT (mexlib.SETTINGS["stringent"]) :
// kl_thr 2.0 / floor 0.2 / mincov 0.9 / agree_frac 0.65. Pour le relache,
// passer --vote_mincov 0.5 --vote_agree_frac 0.5.
params.assign           = params.assign           ?: 'vote'
// NB : l'operateur ?: traite 0 et 0.0 comme faux en Groovy, ce qui ecrasait
// silencieusement un seuil volontairement mis a zero. On teste donc la nullite.
params.vote_kl_thr      = (params.vote_kl_thr     != null) ? params.vote_kl_thr     : 2.0
params.vote_floor       = (params.vote_floor      != null) ? params.vote_floor      : 0.2
params.vote_mincov      = (params.vote_mincov     != null) ? params.vote_mincov     : 0.9
params.vote_min_agree   = (params.vote_min_agree  != null) ? params.vote_min_agree  : 2
params.vote_agree_frac  = (params.vote_agree_frac != null) ? params.vote_agree_frac : 0.65

def event_type = (params.mode == 'c') ? 'cassette' :
                 (params.mode == 'm') ? 'mut_exclusive' : null

if (!params.subset || !file(params.subset).exists()) error "Missing/invalid --subset (file not found)"
if (!params.table  || !file(params.table).exists())  error "Missing/invalid --table (file not found)"
if (!event_type) error "Invalid --mode (must be 'c' or 'm')"

def start_mode = params.start_from.toString().toLowerCase()
if( !['full','transcripts','align','dates'].contains(start_mode) ) {
  error "Invalid --start_from=${params.start_from} (allowed: full, transcripts, align, dates)"
}

def has_msa_input = params.msa_input_path != null && params.msa_input_path.toString().trim().length() > 0

/* ---------------------------
 * 1) Build events list
 * --------------------------- */
process MAKE_EVENT_LIST {
  tag "build_event_list"
  errorStrategy 'terminate'

  input:
    path subset
    path table

  output:
    path "events.tsv"

  script:
  """
  set -euo pipefail

  awk -F',' '
    function trim(s){
      gsub(/\\r/,"",s);
      gsub(/^ *"| *"\$/,"",s);
      gsub(/^[[:space:]]+|[[:space:]]+\$/,"",s);
      return s
    }
    BEGIN{
      while ((getline line < "${subset}") > 0) {
        g = line
        gsub(/\\r/,"",g)
        gsub(/^[[:space:]]+|[[:space:]]+\$/,"",g)
        sub(/\\..*${'\$'}/,"",g)
        if (g != "" && g !~ /^#/) genes[g]=1
      }
      close("${subset}")
    }
    NR==1 {
      for (i=1; i<=NF; i++) {
        h=trim(\$i)
        if (h=="ENSG" || h=="GeneID") ensg_i=i
        else if (h=="EVENT") event_i=i
        else if (h=="Locus" || h=="CO_A") co_a_i=i
        else if (h=="TranscriptID_CAN") can_i=i
        else if (h=="TranscriptID_ALT") alt_i=i
      }
      if (ensg_i==0 || event_i==0) {
        print "[ERROR] Missing required column(s): ENSG (or GeneID) and/or EVENT" > "/dev/stderr"
        exit 1
      }
      next
    }
    {
      id = trim(\$(ensg_i)); sub(/\\..*${'\$'}/,"",id)
      ev = trim(\$(event_i))
      loc= (co_a_i>0 ? trim(\$(co_a_i)) : "")
      can = (can_i>0 ? trim(\$(can_i)) : "")
      alt = (alt_i>0 ? trim(\$(alt_i)) : "")
      if (id in genes && ev != "") {
        key = id "\\t" ev "\\t" loc "\\t" can "\\t" alt
        if (!(key in seen)) { print key; seen[key]=1 }
      }
    }
  ' "${table}" > events.tsv

  echo "[INFO] events.tsv written: ${'\$'}(wc -l < events.tsv) events"
  """
}

/* ---------------------------
 * 2) TRANSCRIPTS
 * --------------------------- */
process TRANSCRIPTS {
  tag { "${gene}/${event}" }
  errorStrategy 'terminate'
  debug true
  cpus 1
  memory '96 GB'
  time '72h'

  input:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id)

  output:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id), path("transcripts.done")

  script:
  """
  set -euo pipefail

  shire_dir="Shire/${event}/"
  if [ "\$(basename "${params.output_base}")" != "${gene}" ] || [ ! -d "${params.output_base}/thoraxe" ]; then
    echo "[ERROR] --output_base must be the '${gene}' folder containing thoraxe/ (got: ${params.output_base})" >&2
    exit 1
  fi
  gene_folder="${params.output_base}"
  output_base_for_gene="\$(dirname "${params.output_base}")"

  mkdir -p "\${gene_folder}/\${shire_dir}/New_alignement/exclusif_paths/" \
           "\${gene_folder}/\${shire_dir}/date_thoraxe/" \
           "\${gene_folder}/\${shire_dir}/date_a3m/"

  cleanup() {
    local exit_code=\$?
    if [ \$exit_code -ne 0 ]; then
      python3 "${projectDir}/reorganize_outputs.py" \
        --gene "${gene}" \
        --event "${event}" \
        --output_base "\${gene_folder}" \
        --msa-input-only 2>/dev/null || true
      # Strip ases.txt to minimal format: only path lines + exon lines
      _ases="\${gene_folder}/\${shire_dir}ases.txt"
      if [ -f "\${_ases}" ]; then
        {
          grep -E "^(CanonicalPath|AlternativePath):" "\${_ases}" 2>/dev/null || true
          echo
          grep -E "^(CAN|ALT) :" "\${_ases}" 2>/dev/null || true
        } > "\${_ases}.tmp" && mv "\${_ases}.tmp" "\${_ases}" || true
      fi
      find "\${gene_folder}/\${shire_dir}" -mindepth 1 -maxdepth 1 \
        ! -name "MSA_input" ! -name "error.txt" ! -name "ases.txt" \
        -exec rm -rf {} + 2>/dev/null || true
    fi
  }
  trap cleanup EXIT

  cmd=(python3 -u "${projectDir}/workflow_a3m_transcript.py"
    --gene "${gene}"
    --base_dir "${params.base_dir}"
    --output_dir "\${output_base_for_gene}"
    --shire_dir "\${shire_dir}"
    --event_type "${event_type}"
    --event_id "${event}"
  )
  if [ -n "${locus}" ]; then cmd+=(--locus "${locus}"); fi
  if [ -n "${can_id}" ]; then cmd+=(--can_id "${can_id}"); fi
  if [ -n "${alt_id}" ]; then cmd+=(--alt_id "${alt_id}"); fi
  if [ -n "${params.msa_input_path ?: ''}" ]; then cmd+=(--msa_input_path "${params.msa_input_path}"); fi
  "\${cmd[@]}"

  echo "OK" > transcripts.done
  """
}

/* ---------------------------
 * CHECK_EVENT_DIR (mode align/dates)
 * --------------------------- */
process CHECK_EVENT_DIR {
  tag { "check_event_dir:${gene}/${event}" }
  errorStrategy 'ignore'

  input:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id)

  output:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id), path("transcripts.done")

  script:
  """
  set -euo pipefail

  shire_dir="Shire/${event}/"
  if [ "\$(basename "${params.output_base}")" != "${gene}" ] || [ ! -d "${params.output_base}/thoraxe" ]; then
    echo "[ERROR] --output_base must be the '${gene}' folder containing thoraxe/ (got: ${params.output_base})" >&2
    exit 1
  fi
  gene_folder="${params.output_base}"

  if [ ! -d "\${gene_folder}/\${shire_dir}" ]; then
    echo "[ERROR] Missing folder: \${gene_folder}/\${shire_dir}" >&2
    exit 1
  fi

  echo "OK" > transcripts.done
  """
}

/* ---------------------------
 * 3) CF_MSA_LABEL (only when !msa_input_path)
 * --------------------------- */
process CF_MSA_LABEL {
  tag { "${gene}/${event}/${label}" }
  errorStrategy 'terminate'
  cpus 8
  memory '96 GB'
  time '72h'

  input:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id), val(label), path(done_in)

  output:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id), val(label), path("cf.done")

  script:
  """
  set -euo pipefail

  shire_dir="Shire/${event}/"
  if [ "\$(basename "${params.output_base}")" != "${gene}" ] || [ ! -d "${params.output_base}/thoraxe" ]; then
    echo "[ERROR] --output_base must be the '${gene}' folder containing thoraxe/ (got: ${params.output_base})" >&2
    exit 1
  fi
  gene_folder="${params.output_base}"
  query_dir="\${gene_folder}/\${shire_dir}/fastas_for_query/${label}"
  output_dir="\${gene_folder}/\${shire_dir}/msas_input/${label}"
  fasta_file="\${query_dir}/transcript.fasta"
  info_file="\${query_dir}/info.txt"

  [ -f "\${fasta_file}" ] || { echo "[ERROR] Missing query FASTA: \${fasta_file}" >&2; exit 1; }
  mkdir -p "\${output_dir}"

  bash "${projectDir}/CF_MSAgeneration.sh" "\${fasta_file}" "\${output_dir}"

  if [ -f "\${info_file}" ]; then
    cp -f "\${info_file}" "\${output_dir}/info.txt"
  fi

  [ -f "\${output_dir}/0.a3m" ] || { echo "[ERROR] Missing generated A3M: \${output_dir}/0.a3m" >&2; exit 1; }
  echo "OK" > cf.done
  """
}

/* ---------------------------
 * 4) ALIGN_LABEL
 * --------------------------- */
process ALIGN_LABEL {
  tag { "${gene}/${event}/${label}" }
  errorStrategy 'ignore'
  cpus 1
  memory '64 GB'
  time '72h'

  input:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id), val(label), path(done_in)

  output:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id), val(label), path("align_label.done")

  script:
  """
  set -euo pipefail

  shire_dir="Shire/${event}/"
  if [ "\$(basename "${params.output_base}")" != "${gene}" ] || [ ! -d "${params.output_base}/thoraxe" ]; then
    echo "[ERROR] --output_base must be the '${gene}' folder containing thoraxe/ (got: ${params.output_base})" >&2
    exit 1
  fi
  gene_folder="${params.output_base}"
  output_base_for_gene="\$(dirname "${params.output_base}")"
  label_dir="\${gene_folder}/\${shire_dir}/msas_input/${label}"
  info_file="\${label_dir}/info.txt"
  a3m_file="\${label_dir}/0.a3m"

  [ -f "\${info_file}" ] || { echo "[ERROR] Missing info.txt: \${info_file}" >&2; exit 1; }
  [ -f "\${a3m_file}" ] || { echo "[ERROR] Missing 0.a3m: \${a3m_file}" >&2; exit 1; }

  gene_id_query="\$(grep -m1 '^GeneID:' "\${info_file}" | cut -d':' -f2- | xargs || true)"
  transcript_id="\$(grep -m1 '^TranscriptID:' "\${info_file}" | cut -d':' -f2- | xargs || true)"

  [ -n "\${gene_id_query}" ] || { echo "[ERROR] GeneID not found in \${info_file}" >&2; exit 1; }
  [ -n "\${transcript_id}" ] || { echo "[ERROR] TranscriptID not found in \${info_file}" >&2; exit 1; }

  python3 "${projectDir}/Alignement_ESG.py" \
    "${gene}" \
    "\${transcript_id}" \
    "\${a3m_file}" \
    "\${gene_id_query}" \
    "\${output_base_for_gene}" \
    "\${shire_dir}" \
    --event_type "${event_type}" \
    --filter_evalue ${params.filter_evalue} \
    ${params.filter_bit     != null ? "--filter_bit "     + params.filter_bit     : ""} \
    ${params.filter_bit_res != null ? "--filter_bit_res " + params.filter_bit_res : ""} \
    --lvl_filter_del ${params.lvl_filter_del} \
    --extand \
    ${params.all_path_and_filter ? "--all_path_and_filter" : params.all_path ? "--all_path" : ""}

  echo "OK" > align_label.done
  """
}

/* ---------------------------
 * CHECK_READY_ALIGN (mode dates)
 * --------------------------- */
process CHECK_READY_ALIGN {
  tag { "check_ready_dates:${gene}/${event}" }
  errorStrategy 'ignore'

  input:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id)

  output:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id), path("align.done")

  script:
  """
  set -euo pipefail

  shire_dir="Shire/${event}/"
  if [ "\$(basename "${params.output_base}")" != "${gene}" ] || [ ! -d "${params.output_base}/thoraxe" ]; then
    echo "[ERROR] --output_base must be the '${gene}' folder containing thoraxe/ (got: ${params.output_base})" >&2
    exit 1
  fi
  gene_folder="${params.output_base}"
  alignment_dir="\${gene_folder}/\${shire_dir}/New_alignement/exclusif_paths/"
  thoraxe_table="\${gene_folder}/thoraxe/s_exon_table.csv"

  [ -f "\${thoraxe_table}" ] || { echo "[ERROR] Missing: \${thoraxe_table}" >&2; exit 1; }

  [ -f "\${alignment_dir}/can_ali.fasta" ] || { echo "[ERROR] Missing: \${alignment_dir}/can_ali.fasta" >&2; exit 1; }
  [ -f "\${alignment_dir}/seed_CAN.fasta" ] || { echo "[ERROR] Missing: \${alignment_dir}/seed_CAN.fasta" >&2; exit 1; }
  if [ "${event_type}" != "cassette" ] && [ "${has_msa_input ? 'true' : 'false'}" != "true" ]; then
    [ -f "\${alignment_dir}/alt_ali.fasta" ] || { echo "[ERROR] Missing: \${alignment_dir}/alt_ali.fasta" >&2; exit 1; }
    [ -f "\${alignment_dir}/seed_ALT.fasta" ] || { echo "[ERROR] Missing: \${alignment_dir}/seed_ALT.fasta" >&2; exit 1; }
  fi

  echo "OK" > align.done
  """
}

/* ---------------------------
 * 5) REDISTRIB (mut_exclusive)
 * --------------------------- */
process REDISTRIB {
  tag { "${gene}/${event}" }
  errorStrategy 'ignore'
  cpus 1
  memory '64 GB'
  time '72h'

  input:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id), path(done_in)

  output:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id), path("redistrib.done")

  when:
    event_type != 'cassette'

  script:
  """
  set -euo pipefail

  shire_dir="Shire/${event}/"
  if [ "\$(basename "${params.output_base}")" != "${gene}" ] || [ ! -d "${params.output_base}/thoraxe" ]; then
    echo "[ERROR] --output_base must be the '${gene}' folder containing thoraxe/ (got: ${params.output_base})" >&2
    exit 1
  fi
  gene_folder="${params.output_base}"
  output_base_for_gene="\$(dirname "${params.output_base}")"
  alignment_dir="\${gene_folder}/\${shire_dir}/New_alignement/exclusif_paths/"

  python3 -u "${projectDir}/Prepare_redistribution.py" "${gene}" "${params.base_dir}" "\${output_base_for_gene}" "\${shire_dir}"

  python3 -u "${projectDir}/Redistribution.py" "${gene}" "${params.base_dir}" "\${output_base_for_gene}" "\${shire_dir}" \
    --filter_evalue ${params.filter_evalue} \
    ${params.filter_bit     != null ? "--filter_bit "     + params.filter_bit     : ""} \
    ${params.filter_bit_res != null ? "--filter_bit_res " + params.filter_bit_res : ""} \
    --treshold_softmax 0.7 \
    --assign ${params.assign} \
    --vote_kl_thr ${params.vote_kl_thr} \
    --vote_floor ${params.vote_floor} \
    --vote_mincov ${params.vote_mincov} \
    --vote_min_agree ${params.vote_min_agree} \
    --vote_agree_frac ${params.vote_agree_frac} \
    --ali_can "\${alignment_dir}/can_ali.fasta" \
    --ali_alt "\${alignment_dir}/alt_ali.fasta"

  echo "OK" > redistrib.done
  """
}

/* ---------------------------
 * 6) ANNOTATE_A3M (noncritical)
 * --------------------------- */
process ANNOTATE_A3M {
  tag { "${gene}/${event}" }
  errorStrategy 'ignore'
  cpus 1
  memory '8 GB'
  time '12h'

  input:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id), path(done_in)

  output:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id), path("annotate.done")

  script:
  """
  set -euo pipefail

  shire_dir="Shire/${event}/"
  if [ "\$(basename "${params.output_base}")" != "${gene}" ] || [ ! -d "${params.output_base}/thoraxe" ]; then
    echo "[ERROR] --output_base must be the '${gene}' folder containing thoraxe/ (got: ${params.output_base})" >&2
    exit 1
  fi
  gene_folder="${params.output_base}"
  alignment_dir="\${gene_folder}/\${shire_dir}/New_alignement/exclusif_paths/"
  msas_dir="\${gene_folder}/\${shire_dir}/msas_input"
  annot_script="${projectDir}/Annotated_a3m_by_exons_and_plot.py"

  if [ ! -f "\${annot_script}" ]; then
    echo "[WARN] Annotated_a3m_by_exons_and_plot.py not found. Skipping."
    echo "OK" > annotate.done
    exit 0
  fi

  if [ ! -d "\${msas_dir}" ]; then
    echo "[WARN] msas_input not found. Skipping."
    echo "OK" > annotate.done
    exit 0
  fi

  if [ ! -f "\${alignment_dir}/can_ali.fasta" ] || [ ! -f "\${alignment_dir}/alt_ali.fasta" ]; then
    echo "[WARN] Missing CAN/ALT MSAs. Skipping."
    echo "OK" > annotate.done
    exit 0
  fi

  # Résoudre le nom des MSA non filtrés selon le mode :
  #   cassette        -> can_no_filtered.fasta      (Alignement_ESG.py)
  #   mut_exclusive   -> can_ali_no_filtered.fasta  (Redistribution.py)
  can_nf="\${alignment_dir}/can_no_filtered.fasta"
  [ -f "\${can_nf}" ] || can_nf="\${alignment_dir}/can_ali_no_filtered.fasta"
  alt_nf="\${alignment_dir}/alt_no_filtered.fasta"
  [ -f "\${alt_nf}" ] || alt_nf="\${alignment_dir}/alt_ali_no_filtered.fasta"

  if [ ! -f "\${can_nf}" ] || [ ! -f "\${alt_nf}" ]; then
    echo "[WARN] Missing no_filtered MSAs (tried can_no_filtered/can_ali_no_filtered). Skipping."
    echo "OK" > annotate.done
    exit 0
  fi

  while IFS= read -r a3m_file; do
    [ -z "\${a3m_file:-}" ] && continue
    annotated_dir="\$(dirname "\${a3m_file}")"
    annotated_out="\${annotated_dir}/0_annotated_a3m.a3m"
    plot_can="\${annotated_dir}/MSA1_plot.png"
    plot_alt="\${annotated_dir}/MSA2_plot.png"

    python3 "\${annot_script}" \
      --a3m "\${a3m_file}" \
      --can_msa "\${can_nf}" \
      --alt_msa "\${alt_nf}" \
      --out_a3m "\${annotated_out}" \
      --plot_can "\${plot_can}" \
      --plot_alt "\${plot_alt}" \
      || echo "[WARN] Annotated_a3m_by_exons_and_plot failed for \${a3m_file}"
  done < <(find "\${msas_dir}" -type f -name '0.a3m' -print)

  echo "OK" > annotate.done
  """
}

/* ---------------------------
 * 7) MSA_ENTROPY (noncritical)
 * --------------------------- */
process MSA_ENTROPY {
  tag { "${gene}/${event}" }
  errorStrategy 'ignore'
  cpus 1
  memory '8 GB'
  time '12h'

  input:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id), path(done_in)

  output:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id), path("msa_entropy.done")

  script:
  """
  set -euo pipefail

  shire_dir="Shire/${event}/"
  if [ "\$(basename "${params.output_base}")" != "${gene}" ] || [ ! -d "${params.output_base}/thoraxe" ]; then
    echo "[ERROR] --output_base must be the '${gene}' folder containing thoraxe/ (got: ${params.output_base})" >&2
    exit 1
  fi
  gene_folder="${params.output_base}"
  alignment_dir="\${gene_folder}/\${shire_dir}/New_alignement/exclusif_paths/"
  qc_script="${projectDir}/MSA_entropy_plot.py"

  if [ ! -f "\${qc_script}" ]; then
    echo "[WARN] MSA_entropy_plot.py not found. Skipping."
    echo "OK" > msa_entropy.done
    exit 0
  fi

  if [ ! -d "\${alignment_dir}" ]; then
    echo "[WARN] Alignment directory not found. Skipping."
    echo "OK" > msa_entropy.done
    exit 0
  fi

  python3 -u "\${qc_script}" "\${alignment_dir}" "${params.mode}" \
    || echo "[WARN] MSA_entropy_plot failed for ${gene}/${event}"

  echo "OK" > msa_entropy.done
  """
}

/* ---------------------------
 * 8) DATE_A3M
 * --------------------------- */
process DATE_A3M {
  tag { "${gene}/${event}" }
  errorStrategy 'ignore'
  cpus 1
  memory '24 GB'
  time '24h'

  input:
    tuple val(gene), val(event)

  output:
    tuple val(gene), val(event), path("date_a3m.done")

  script:
  """
  set -euo pipefail

  shire_dir="Shire/${event}/"
  if [ "\$(basename "${params.output_base}")" != "${gene}" ] || [ ! -d "${params.output_base}/thoraxe" ]; then
    echo "[ERROR] --output_base must be the '${gene}' folder containing thoraxe/ (got: ${params.output_base})" >&2
    exit 1
  fi
  gene_folder="${params.output_base}"
  alignment_dir="\${gene_folder}/\${shire_dir}/New_alignement/exclusif_paths/"
  a3m_date_dir="\${gene_folder}/\${shire_dir}/date_a3m/"
  thoraxe_table="\${gene_folder}/thoraxe/s_exon_table.csv"

  mkdir -p "\${a3m_date_dir}"

  if [ -f "\${alignment_dir}/alt_ali.fasta" ] && [ -f "\${alignment_dir}/can_ali.fasta" ] && [ -f "\${thoraxe_table}" ]; then
    python3 -u "${projectDir}/date_by_two_msa.py" "\${a3m_date_dir}" \
      "\${alignment_dir}/alt_ali.fasta" \
      "\${alignment_dir}/can_ali.fasta" \
      "\${thoraxe_table}" \
      --event_type "${event_type}" \
      ${params.timetree_dir          ? "--timetree_dir '${params.timetree_dir}'"                     : ""} \
      ${params.reconstruction_method ? "--reconstruction_method ${params.reconstruction_method}"     : ""} \
      ${ (params.msa_input_path ?: "").toString().trim() ? "--omic" : "" } \
      || echo "[WARN] date_by_two_msa (A3M) failed for ${gene}/${event}"
  else
    echo "[WARN] A3M dating skipped (missing ali_* or table)."
  fi

  echo "OK" > date_a3m.done
  """
}

/* ---------------------------
 * 10) REORGANIZE_OUTPUTS
 * --------------------------- */
process REORGANIZE_OUTPUTS {
  tag { "${gene}/${event}" }
  errorStrategy 'terminate'
  cpus 1
  memory '32 GB'
  time '6h'

  input:
    tuple val(gene), val(event), path(a3m_done)

  output:
    tuple val(gene), val(event), path("reorganize.done")

  script:
  """
  set -euo pipefail

  if [ "\$(basename "${params.output_base}")" != "${gene}" ] || [ ! -d "${params.output_base}/thoraxe" ]; then
    echo "[ERROR] --output_base must be the '${gene}' folder containing thoraxe/ (got: ${params.output_base})" >&2
    exit 1
  fi

  python3 -u "${projectDir}/reorganize_outputs.py" \
    --gene "${gene}" \
    --event "${event}" \
    --output_base "${params.output_base}" \
    --mode "${params.mode}" \
    ${params.all_path_and_filter || params.all_path ? "--all-path" : ""}

  echo "OK" > reorganize.done
  """
}

/* ---------------------------
 * WORKFLOW
 * --------------------------- */
workflow {

  // inputs
  Channel.fromPath(params.subset).set { subset_ch }
  Channel.fromPath(params.table).set { table_ch }

  // build list
  def events_tsv = MAKE_EVENT_LIST(subset_ch, table_ch)

  // parse events -> ONE definition only
  def evCounter = new java.util.concurrent.atomic.AtomicInteger(0)
  def events_ch = events_tsv
    .splitText()
    .filter { it?.trim() }
    .map { line ->
      def parts = line.split(/\t/)
      assert parts.size() >= 2
      while (parts.size() < 5) { parts += "" }
      def idx = evCounter.incrementAndGet()
      println String.format("[EVENT %d] %s | %s | %s", idx, parts[0], parts[1], parts[2])
      tuple(parts[0].trim(), parts[1].trim(), parts[2].trim(), parts[3].trim(), parts[4].trim())
    }

  // decide upstream channel
  def tr_ch = (start_mode == 'align' || start_mode == 'dates') \
    ? CHECK_EVENT_DIR(events_ch) \
    : TRANSCRIPTS(events_ch)

  def expected_labels = (event_type == 'cassette' || has_msa_input) ? ['can'] : ['can', 'alt']

  def pre_align_ch
  if( start_mode == 'align' || start_mode == 'dates' || has_msa_input ) {
    pre_align_ch = tr_ch
  } else {
    def cf_inputs_ch = tr_ch.flatMap { gene, event, locus, can_id, alt_id, done ->
      expected_labels.collect { label -> tuple(gene, event, locus, can_id, alt_id, label, done) }
    }

    def cf_done_ch = CF_MSA_LABEL(cf_inputs_ch)

    pre_align_ch = cf_done_ch
      .map { gene, event, locus, can_id, alt_id, label, done ->
        tuple([gene, event, locus, can_id, alt_id], label, done)
      }
      .groupTuple()
      .map { key, labels, done_files ->
        def expected = (expected_labels as Set)
        def observed = (labels as Set)
        if( observed != expected ) {
          error "CF labels mismatch for ${key}: expected=${expected} observed=${observed}"
        }
        tuple(key[0], key[1], key[2], key[3], key[4], done_files[0])
      }
  }

  def align_ch
  if( start_mode == 'dates' ) {
    align_ch = CHECK_READY_ALIGN(events_ch)
  } else {
    def align_inputs_ch = pre_align_ch.flatMap { gene, event, locus, can_id, alt_id, done ->
      expected_labels.collect { label -> tuple(gene, event, locus, can_id, alt_id, label, done) }
    }

    def align_label_ch = ALIGN_LABEL(align_inputs_ch)

    align_ch = align_label_ch
      .map { gene, event, locus, can_id, alt_id, label, done ->
        tuple([gene, event, locus, can_id, alt_id], label, done)
      }
      .groupTuple()
      .map { key, labels, done_files ->
        def expected = (expected_labels as Set)
        def observed = (labels as Set)
        if( observed != expected ) {
          error "ALIGN labels mismatch for ${key}: expected=${expected} observed=${observed}"
        }
        tuple(key[0], key[1], key[2], key[3], key[4], done_files[0])
      }
  }

  def final_ch
  if( start_mode == 'dates' ) {
    // align_ch already from CHECK_READY_ALIGN
    final_ch = align_ch
  } else if( event_type == 'cassette' || has_msa_input ) {
    final_ch = align_ch
  } else {
    final_ch = REDISTRIB(align_ch)
  }

  def run_noncritical = (params.run_noncritical instanceof Boolean) \
    ? params.run_noncritical \
    : params.run_noncritical.toString().toBoolean()

  def post_annotate_ch = (run_noncritical && start_mode != 'dates') \
    ? ANNOTATE_A3M(final_ch) \
    : final_ch

  def post_noncritical_ch = (run_noncritical && start_mode != 'dates') \
    ? MSA_ENTROPY(post_annotate_ch) \
    : post_annotate_ch

  def gene_event_ch = post_noncritical_ch.map { gene, event, locus, can_id, alt_id, done -> tuple(gene, event) }

  // dates
  def date_a3m_ch = DATE_A3M(gene_event_ch)

  REORGANIZE_OUTPUTS(date_a3m_ch)
}
