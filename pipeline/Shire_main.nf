#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
  Modes:
    --start_from full|transcripts|align|dates
      - full / transcripts : TRANSCRIPTS -> ALIGN -> (REDISTRIB si mut_exclusive) -> (ANNOTATE_A3M si run_noncritical) -> dates
      - align              : saute TRANSCRIPTS, fait juste checks dossier event -> ALIGN -> ...
      - dates              : saute tout, vérifie juste que les fichiers nécessaires existent -> DATE_THORAXE + DATE_A3M

    --run_noncritical true|false  (default true)
*/

params.subset         = params.subset         ?: null
params.table          = params.table          ?: null
params.mode           = params.mode           ?: null
params.base_dir       = params.base_dir       ?: projectDir
params.output_base    = params.output_base    ?: "${launchDir}/shire_results"
params.omic_msa       = params.omic_msa       ?: false
params.start_from     = params.start_from     ?: "full"
params.run_noncritical= (params.run_noncritical == null ? true : params.run_noncritical)

def event_type = (params.mode == 'c') ? 'cassette' :
                 (params.mode == 'm') ? 'mut_exclusive' : null

if (!params.subset || !file(params.subset).exists()) error "Missing/invalid --subset (file not found)"
if (!params.table  || !file(params.table).exists())  error "Missing/invalid --table (file not found)"
if (!event_type) error "Invalid --mode (must be 'c' or 'm')"

def start_mode = params.start_from.toString().toLowerCase()
if( !['full','transcripts','align','dates'].contains(start_mode) ) {
  error "Invalid --start_from=${params.start_from} (allowed: full, transcripts, align, dates)"
}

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
  errorStrategy 'ignore'
  cpus 1
  memory '32 GB'
  time '72h'

  input:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id)

  output:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id), path("transcripts.done")

  script:
  """
  set -euo pipefail

  shire_dir="Shire/${event}/"
  gene_folder="${params.output_base}/${gene}"

  mkdir -p "\${gene_folder}/\${shire_dir}/New_alignement/exclusif_paths/" \
           "\${gene_folder}/\${shire_dir}/date_thoraxe/" \
           "\${gene_folder}/\${shire_dir}/date_a3m/"

  omic_flag="${params.omic_msa ? 'true' : 'false'}"
  cmd=(python3 -u "${projectDir}/workflow_a3m_transcript.py"
    --gene "${gene}"
    --base_dir "${params.base_dir}"
    --output_dir "${params.output_base}"
    --shire_dir "\${shire_dir}"
    --event_type "${event_type}"
    --event_id "${event}"
  )
  if [ -n "${locus}" ]; then cmd+=(--locus "${locus}"); fi
  if [ -n "${can_id}" ]; then cmd+=(--can_id "${can_id}"); fi
  if [ -n "${alt_id}" ]; then cmd+=(--alt_id "${alt_id}"); fi
  if [ "\${omic_flag}" = "true" ]; then cmd+=(--omic_msa); fi
  "\${cmd[@]}"

  if [ -f "\${gene_folder}/\${shire_dir}/Omic_MSA_error.txt" ]; then
    echo "[ERROR] Omic_MSA_error.txt present for ${gene}/${event}" >&2
    exit 1
  fi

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
  gene_folder="${params.output_base}/${gene}"

  if [ ! -d "\${gene_folder}/\${shire_dir}" ]; then
    echo "[ERROR] Missing folder: \${gene_folder}/\${shire_dir}" >&2
    exit 1
  fi

  echo "OK" > transcripts.done
  """
}

/* ---------------------------
 * 3) ALIGN
 * --------------------------- */
process ALIGN {
  tag { "${gene}/${event}" }
  errorStrategy 'ignore'
  cpus 1
  memory '32 GB'
  time '72h'

  input:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id), path(done_in)

  output:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id), path("align.done")

  script:
  """
  set -euo pipefail

  shire_dir="Shire/${event}/"

  python3 "${projectDir}/workflow_alignement.py" \
    --gene "${gene}" \
    --base_dir "${params.base_dir}" \
    --output_dir "${params.output_base}" \
    --shire_dir "\${shire_dir}" \
    --event_type "${event_type}" \
    --filter_cassette 0.0 \
    --extand

  echo "OK" > align.done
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
  gene_folder="${params.output_base}/${gene}"
  alignment_dir="\${gene_folder}/\${shire_dir}/New_alignement/exclusif_paths/"
  thoraxe_table="\${gene_folder}/thoraxe/s_exon_table.csv"

  [ -f "\${thoraxe_table}" ] || { echo "[ERROR] Missing: \${thoraxe_table}" >&2; exit 1; }

  [ -f "\${alignment_dir}/alt_ali.fasta" ] || { echo "[ERROR] Missing: \${alignment_dir}/alt_ali.fasta" >&2; exit 1; }
  [ -f "\${alignment_dir}/can_ali.fasta" ] || { echo "[ERROR] Missing: \${alignment_dir}/can_ali.fasta" >&2; exit 1; }

  [ -f "\${alignment_dir}/seed_ALT.fasta" ] || { echo "[ERROR] Missing: \${alignment_dir}/seed_ALT.fasta" >&2; exit 1; }
  [ -f "\${alignment_dir}/seed_CAN.fasta" ] || { echo "[ERROR] Missing: \${alignment_dir}/seed_CAN.fasta" >&2; exit 1; }

  echo "OK" > align.done
  """
}

/* ---------------------------
 * 4) REDISTRIB (mut_exclusive)
 * --------------------------- */
process REDISTRIB {
  tag { "${gene}/${event}" }
  errorStrategy 'ignore'
  cpus 1
  memory '32 GB'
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
  gene_folder="${params.output_base}/${gene}"
  alignment_dir="\${gene_folder}/\${shire_dir}/New_alignement/exclusif_paths/"

  python3 -u "${projectDir}/Prepare_redistribution.py" "${gene}" "${params.base_dir}" "${params.output_base}" "\${shire_dir}"

  python3 -u "${projectDir}/Redistribution.py" "${gene}" "${params.base_dir}" "${params.output_base}" "\${shire_dir}" \
    --treshold_filtration 1.3 \
    --treshold_softmax 0.7 \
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
  gene_folder="${params.output_base}/${gene}"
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

  while IFS= read -r a3m_file; do
    [ -z "\${a3m_file:-}" ] && continue
    annotated_dir="\$(dirname "\${a3m_file}")"
    annotated_out="\${annotated_dir}/0_annotated_a3m.a3m"
    plot_can="\${annotated_dir}/MSA1_plot.png"
    plot_alt="\${annotated_dir}/MSA2_plot.png"

    python3 "\${annot_script}" \
      --a3m "\${a3m_file}" \
      --can_msa "\${alignment_dir}/can_ali.fasta" \
      --alt_msa "\${alignment_dir}/alt_ali.fasta" \
      --out_a3m "\${annotated_out}" \
      --plot_can "\${plot_can}" \
      --plot_alt "\${plot_alt}" \
      || echo "[WARN] Annotated_a3m_by_exons_and_plot failed for \${a3m_file}"
  done < <(find "\${msas_dir}" -type f -name '0.a3m' -print)

  echo "OK" > annotate.done
  """
}

/* ---------------------------
 * 7) DATE_THORAXE
 * --------------------------- */
process DATE_THORAXE {
  tag { "${gene}/${event}" }
  errorStrategy 'ignore'
  cpus 1
  memory '8 GB'
  time '24h'

  input:
    tuple val(gene), val(event)

  output:
    path "date_thoraxe.done", optional: true

  script:
  """
  set -euo pipefail

  shire_dir="Shire/${event}/"
  gene_folder="${params.output_base}/${gene}"
  alignment_dir="\${gene_folder}/\${shire_dir}/New_alignement/exclusif_paths/"
  thoraxe_date_dir="\${gene_folder}/\${shire_dir}/date_thoraxe/"
  thoraxe_table="\${gene_folder}/thoraxe/s_exon_table.csv"

  mkdir -p "\${thoraxe_date_dir}"

  if [ -f "\${alignment_dir}/seed_ALT.fasta" ] && [ -f "\${alignment_dir}/seed_CAN.fasta" ] && [ -f "\${thoraxe_table}" ]; then
    python3 -u "${projectDir}/date_by_two_msa.py" "\${thoraxe_date_dir}" \
      "\${alignment_dir}/seed_ALT.fasta" \
      "\${alignment_dir}/seed_CAN.fasta" \
      "\${thoraxe_table}" \
      || echo "[WARN] date_by_two_msa (ThorAxe) failed for ${gene}/${event}"
  else
    echo "[WARN] ThorAxe dating skipped (missing seed_* or table)."
  fi

  echo "OK" > date_thoraxe.done
  """
}

/* ---------------------------
 * 8) DATE_A3M
 * --------------------------- */
process DATE_A3M {
  tag { "${gene}/${event}" }
  errorStrategy 'ignore'
  cpus 1
  memory '8 GB'
  time '24h'

  input:
    tuple val(gene), val(event)

  output:
    path "date_a3m.done", optional: true

  script:
  """
  set -euo pipefail

  shire_dir="Shire/${event}/"
  gene_folder="${params.output_base}/${gene}"
  alignment_dir="\${gene_folder}/\${shire_dir}/New_alignement/exclusif_paths/"
  a3m_date_dir="\${gene_folder}/\${shire_dir}/date_a3m/"
  thoraxe_table="\${gene_folder}/thoraxe/s_exon_table.csv"

  mkdir -p "\${a3m_date_dir}"

  if [ -f "\${alignment_dir}/alt_ali.fasta" ] && [ -f "\${alignment_dir}/can_ali.fasta" ] && [ -f "\${thoraxe_table}" ]; then
    python3 -u "${projectDir}/date_by_two_msa.py" "\${a3m_date_dir}" \
      "\${alignment_dir}/alt_ali.fasta" \
      "\${alignment_dir}/can_ali.fasta" \
      "\${thoraxe_table}" \
      || echo "[WARN] date_by_two_msa (A3M) failed for ${gene}/${event}"
  else
    echo "[WARN] A3M dating skipped (missing ali_* or table)."
  fi

  echo "OK" > date_a3m.done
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
      tuple(parts[0], parts[1], parts[2], parts[3], parts[4])
    }

  // decide upstream channel
  def tr_ch = (start_mode == 'align' || start_mode == 'dates') \
    ? CHECK_EVENT_DIR(events_ch) \
    : TRANSCRIPTS(events_ch)

  def align_ch = (start_mode == 'dates') \
    ? CHECK_READY_ALIGN(events_ch) \
    : ALIGN(tr_ch)

  def final_ch
  if( start_mode == 'dates' ) {
    // align_ch already from CHECK_READY_ALIGN
    final_ch = align_ch
  } else if( event_type == 'cassette' ) {
    final_ch = align_ch
  } else {
    final_ch = REDISTRIB(align_ch)
  }

  def run_noncritical = (params.run_noncritical instanceof Boolean) \
    ? params.run_noncritical \
    : params.run_noncritical.toString().toBoolean()

  def post_noncritical_ch = (run_noncritical && start_mode != 'dates') \
    ? ANNOTATE_A3M(final_ch) \
    : final_ch

  def gene_event_ch = post_noncritical_ch.map { gene, event, locus, can_id, alt_id, done -> tuple(gene, event) }

  // dates always
  DATE_THORAXE(gene_event_ch)
  DATE_A3M(gene_event_ch)
}
