#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
  Shire — dating the emergence of an alternative splicing event.

  Event modes
    --mode c   cassette exon (skipped exon, micro-exon): one query transcript,
               one input MSA. Homologues are split into PRESENCE / ABSENCE of
               the exon.
    --mode m   mutually exclusive exons: two query transcripts (one per form),
               two input MSAs. Homologues are assigned to the CAN or the ALT
               form by the column vote.

  MSA input
    The pipeline does not build the homologue MSAs. Run `shire prepare` first
    (--stop_after transcripts): it selects the query transcript(s) and writes
    fastas_for_query/<label>/transcript.fasta. Build one MSA per query with the
    tool of your choice (tools/colabfold_msa.sh reproduces what we used), then
    pass them back:
        --msa_can <file>              (mode c and mode m)
        --msa_alt <file>              (mode m only)
    A single gene-family MSA covering several transcripts can be given instead
    with --msa_input_path <gene folder>; the query is then picked inside the
    alignment by best match against the ThorAxe transcripts (mode c).

  Entry points
    --start_from full|transcripts|align|dates
      full / transcripts : TRANSCRIPTS -> STAGE_MSA -> ALIGN -> (REDISTRIB if
                           mode m) -> (ANNOTATE_A3M + MSA_ENTROPY) -> dating
      align              : event folder already holds msas_input/<label>/0.a3m
      dates              : event folder already holds the CAN/ALT alignments
    --stop_after transcripts  : stop once the query FASTAs are written
    --run_noncritical true|false  (default true)
*/

params.subset         = params.subset         ?: null
params.table          = params.table          ?: null
params.mode           = params.mode           ?: null
params.base_dir       = params.base_dir       ?: projectDir
params.output_base    = params.output_base    ?: "${launchDir}/shire_results"
params.msa_input_path = params.msa_input_path ?: null
params.msa_can        = params.msa_can        ?: null
params.msa_alt        = params.msa_alt        ?: null
params.stop_after     = params.stop_after     ?: null
params.start_from     = params.start_from     ?: "full"
params.run_noncritical      = (params.run_noncritical == null ? true : params.run_noncritical)
params.all_path             = false
params.all_path_and_filter  = false
params.lvl_filter_del       = params.lvl_filter_del ?: 2
params.absence_flancs_adjacents = false
// Assignation CAN/ALT du pool (mut_exclusive) : vote par colonnes
// discriminantes, ou softmax historique. Ce fichier ne declare aucune valeur,
// il verifie seulement qu'elles sont fournies : les defauts du pipeline sont
// dans pipeline/nextflow_shire.config. Redistribution.py garde son propre
// VOTE_DEFAULTS pour pouvoir etre lance seul ; le pipeline lui passe toujours
// les six explicitement, donc cette copie n'est jamais celle qui decide.
// Une valeur volontairement mise a zero est legitime, d'ou le test de nullite
// plutot que l'operateur ?: (qui traite 0 comme faux).
['assign', 'vote_kl_thr', 'vote_floor', 'vote_mincov', 'vote_min_agree',
 'vote_agree_frac', 'treshold_softmax'].each { key ->
  if( params[key] == null ) {
    error "Missing parameter ${key}. The defaults live in pipeline/nextflow_shire.config; " +
          "run with -c <that file> (the shire command does it for you)."
  }
}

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

def stop_after = params.stop_after ? params.stop_after.toString().toLowerCase() : null
if( stop_after != null && stop_after != 'transcripts' ) {
  error "Invalid --stop_after=${params.stop_after} (allowed: transcripts)"
}

// One label per query transcript: 'can' alone for a cassette exon, 'can' and
// 'alt' for mutually exclusive exons. A gene-family MSA (--msa_input_path)
// carries every form at once, so it also resolves to a single label.
def expected_labels = (event_type == 'cassette' || has_msa_input) ? ['can'] : ['can', 'alt']

/* ---------------------------
 * Input MSAs
 * The pipeline never builds them. Either one file per form (--msa_can /
 * --msa_alt), or one gene-family alignment (--msa_input_path).
 * --------------------------- */
// Donnees de reference : un chemin faux ferait retomber la datation sur une
// AUTRE methode de reconstruction, ce qui change la date sans rien casser.
if( params.timetree_dir && !file(params.timetree_dir.toString()).exists() ) {
  error "--timetree_dir not found: ${params.timetree_dir}"
}
if( !params.timetree_dir ) {
  log.warn "--timetree_dir not given: an MSA whose headers carry no lineage (ColabFold) cannot be dated without the NCBI taxonomy it holds."
}
if( params.ott_dir && !file(params.ott_dir.toString()).exists() ) {
  error "--ott_dir not found: ${params.ott_dir}"
}
if( params.reconstruction_method in ['hard_dollo','pastml'] && !params.timetree_dir ) {
  error "--reconstruction_method ${params.reconstruction_method} needs --timetree_dir (it runs on a dated tree)."
}
// Methode par defaut, fixee ici pour etre ecrite dans parameters.txt. Exon saute :
// Hard Dollo des que les arbres TimeTree sont la, Sankoff sinon. Formes
// exclusives : fitch, la date etant le MRCA des porteurs de chaque forme.
def has_timetree = params.timetree_dir && [
  'Time_tree/TimeTree v5 Final.nwk',
  'Time_tree/TTOL v5.1 Species Tree - Internal NCBI ID Labelled.nwk',
  'ncbi_taxonomy/names.dmp'
].every { file("${params.timetree_dir}/${it}").exists() }
def reconstruction_method = params.reconstruction_method ?:
  (event_type == 'mut_exclusive' ? 'fitch' : has_timetree ? 'hard_dollo' : 'sankoff')
if( event_type == 'cassette' && !params.reconstruction_method && !has_timetree ) {
  log.warn "No TimeTree tree under --timetree_dir: skipped exons are dated with sankoff instead of hard_dollo."
}

def msa_for_label = [:]
def needs_staged_msa = (stop_after == null) && (start_mode in ['full','transcripts']) && !has_msa_input

if( has_msa_input && (params.msa_can || params.msa_alt) ) {
  error "--msa_input_path cannot be combined with --msa_can/--msa_alt: pick one way of providing the alignment."
}
if( event_type == 'mut_exclusive' && has_msa_input ) {
  error """--msa_input_path is not usable with --mode m.
  A single gene-family alignment carries one query, so the homologue pool is never
  split between the two forms: REDISTRIB is skipped, alt_ali.fasta is never written
  and the dating step silently finds nothing to date.
  Mode m needs one alignment per form: --msa can=<file> --msa alt=<file>."""
}
if( event_type == 'cassette' && params.msa_alt ) {
  error "--msa_alt is only meaningful with --mode m (a cassette event has a single query transcript)."
}

if( needs_staged_msa ) {
  def given = ['can': params.msa_can, 'alt': params.msa_alt]
  expected_labels.each { label ->
    def value = given[label]
    if( value == null || value.toString().trim().isEmpty() ) {
      error """Missing --msa_${label}.
  ${event_type == 'cassette' ? 'A cassette event needs one input MSA (--msa_can).' : 'Mutually exclusive exons need one input MSA per form (--msa_can and --msa_alt).'}
  Run the same command with --stop_after transcripts first: it writes the query
  sequence of each form to <output_base>/Shire/<event>/fastas_for_query/<label>/transcript.fasta.
  Build one MSA per query, then pass them back with --msa_can/--msa_alt."""
    }
    def handle = file(value.toString())
    if( !handle.exists() ) error "Input MSA not found: ${value} (--msa_${label})"
    msa_for_label[label] = handle.toAbsolutePath().toString()
  }
  if( expected_labels.size() > 1 && msa_for_label['can'] == msa_for_label['alt'] ) {
    error "--msa_can and --msa_alt point to the same file (${msa_for_label['can']}): mode m needs the MSA of each form."
  }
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
  errorStrategy 'terminate'
  debug true
  cpus 1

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
        ! -name "MSA_input" ! -name "error.txt" ! -name "status.txt" ! -name "ases.txt" \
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
    # errorStrategy 'ignore' : sans trace ecrite, cet echec serait invisible.
    mkdir -p "\${gene_folder}/\${shire_dir}"
    echo "[CHECK_EVENT_DIR] Missing folder: \${gene_folder}/\${shire_dir}" \
      > "\${gene_folder}/\${shire_dir}/error.txt"
    exit 1
  fi

  echo "OK" > transcripts.done
  """
}

/* ---------------------------
 * 3) STAGE_MSA — put the user-provided MSA where the aligner expects it
 *
 * One call per label: the file given with --msa_can / --msa_alt becomes
 * msas_input/<label>/0.a3m, and the query description written by TRANSCRIPTS
 * (fastas_for_query/<label>/info.txt) travels with it. stage_msa.py refuses an
 * alignment whose first sequence is not the query transcript of that label,
 * which is the one mistake that would otherwise run to completion and give a
 * wrong answer.
 * --------------------------- */
process STAGE_MSA {
  tag { "${gene}/${event}/${label}" }
  errorStrategy 'terminate'

  input:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id), val(label), val(msa_file), path(done_in)

  output:
    tuple val(gene), val(event), val(locus), val(can_id), val(alt_id), val(label), path("stage_msa.done")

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

  python3 "${projectDir}/stage_msa.py" \
    --msa "${msa_file}" \
    --query "\${query_dir}/transcript.fasta" \
    --info "\${query_dir}/info.txt" \
    --out-dir "\${output_dir}" \
    --label "${label}"

  echo "OK" > stage_msa.done
  """
}

/* ---------------------------
 * 4) ALIGN_LABEL
 * --------------------------- */
process ALIGN_LABEL {
  tag { "${gene}/${event}/${label}" }
  errorStrategy 'ignore'
  cpus 1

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

  # meme raison que plus bas : sans trace dans le dossier de l'event, un echec
  # absorbe par errorStrategy 'ignore' ne laisse aucun diagnostic.
  die() {
    echo "\$1" >&2
    mkdir -p "\${gene_folder}/\${shire_dir}"
    echo "[ALIGN_LABEL ${label}] \$1" > "\${gene_folder}/\${shire_dir}/error.txt"
    exit 1
  }

  [ -f "\${info_file}" ] || die "[ERROR] Missing info.txt: \${info_file}"
  [ -f "\${a3m_file}" ] || die "[ERROR] Missing 0.a3m: \${a3m_file}"

  gene_id_query="\$(grep -m1 '^GeneID:' "\${info_file}" | cut -d':' -f2- | xargs || true)"
  transcript_id="\$(grep -m1 '^TranscriptID:' "\${info_file}" | cut -d':' -f2- | xargs || true)"

  [ -n "\${gene_id_query}" ] || die "[ERROR] GeneID not found in \${info_file}"
  [ -n "\${transcript_id}" ] || die "[ERROR] TranscriptID not found in \${info_file}"

  # errorStrategy 'ignore' laisse un event echouer sans tuer le gene, mais le
  # .command.err part avec le work-dir : on recopie donc le diagnostic dans le
  # dossier de l'event, ou reorganize_outputs.py et l'utilisateur le trouveront.
  if ! python3 "${projectDir}/Alignement_ESG.py" \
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
    ${params.absence_flancs_adjacents ? "--absence_flancs_adjacents" : ""} \
    --extand \
    ${params.all_path_and_filter ? "--all_path_and_filter" : params.all_path ? "--all_path" : ""} \
    2> align_label.err ; then
    cat align_label.err >&2
    mkdir -p "\${gene_folder}/\${shire_dir}"
    {
      echo "[ALIGN_LABEL ${label}] Alignement_ESG.py failed"
      tail -n 40 align_label.err
    } > "\${gene_folder}/\${shire_dir}/error.txt"
    exit 1
  fi
  cat align_label.err >&2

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

  # errorStrategy 'ignore' : on laisse une trace dans le dossier de l'event.
  die() {
    echo "\$1" >&2
    mkdir -p "\${gene_folder}/\${shire_dir}"
    echo "[CHECK_READY_ALIGN] \$1" > "\${gene_folder}/\${shire_dir}/error.txt"
    exit 1
  }

  [ -f "\${thoraxe_table}" ] || die "[ERROR] Missing: \${thoraxe_table}"

  [ -f "\${alignment_dir}/can_ali.fasta" ] || die "[ERROR] Missing: \${alignment_dir}/can_ali.fasta"
  [ -f "\${alignment_dir}/seed_CAN.fasta" ] || die "[ERROR] Missing: \${alignment_dir}/seed_CAN.fasta"
  if [ "${event_type}" != "cassette" ] && [ "${has_msa_input ? 'true' : 'false'}" != "true" ]; then
    [ -f "\${alignment_dir}/alt_ali.fasta" ] || die "[ERROR] Missing: \${alignment_dir}/alt_ali.fasta"
    [ -f "\${alignment_dir}/seed_ALT.fasta" ] || die "[ERROR] Missing: \${alignment_dir}/seed_ALT.fasta"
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

  # errorStrategy 'ignore' : ces deux scripts sont sur le chemin critique, un echec
  # muet retirerait l'event du canal sans laisser de diagnostic.
  trace_echec() {
    mkdir -p "\${gene_folder}/\${shire_dir}"
    {
      echo "[REDISTRIB] \$1 failed for ${gene}/${event}"
      tail -n 40 redistrib.err 2>/dev/null || true
    } > "\${gene_folder}/\${shire_dir}/error.txt"
  }

  python3 -u "${projectDir}/Prepare_redistribution.py" "${gene}" "${params.base_dir}" "\${output_base_for_gene}" "\${shire_dir}" \
    2> redistrib.err || { cat redistrib.err >&2; trace_echec "Prepare_redistribution.py"; exit 1; }
  cat redistrib.err >&2

  python3 -u "${projectDir}/Redistribution.py" "${gene}" "${params.base_dir}" "\${output_base_for_gene}" "\${shire_dir}" \
    --filter_evalue ${params.filter_evalue} \
    ${params.filter_bit     != null ? "--filter_bit "     + params.filter_bit     : ""} \
    ${params.filter_bit_res != null ? "--filter_bit_res " + params.filter_bit_res : ""} \
    --treshold_softmax ${params.treshold_softmax} \
    --assign ${params.assign} \
    --vote_kl_thr ${params.vote_kl_thr} \
    --vote_floor ${params.vote_floor} \
    --vote_mincov ${params.vote_mincov} \
    --vote_min_agree ${params.vote_min_agree} \
    --vote_agree_frac ${params.vote_agree_frac} \
    --ali_can "\${alignment_dir}/can_ali.fasta" \
    --ali_alt "\${alignment_dir}/alt_ali.fasta" \
    2> redistrib.err || { cat redistrib.err >&2; trace_echec "Redistribution.py"; exit 1; }
  cat redistrib.err >&2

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
      ${params.ott_dir               ? "--ott_dir '${params.ott_dir}'"                               : ""} \
      --reconstruction_method ${reconstruction_method} \
      ${ (params.msa_input_path ?: "").toString().trim() ? "--omic" : "" } \
      2> date_a3m.err || {
        # L'ancien "|| echo [WARN]" rendait l'echec invisible : le .done etait ecrit,
        # le process sortait en 0, REORGANIZE_OUTPUTS rangeait l'event proprement et
        # on se retrouvait avec un phylogeny/ sans dating.txt et aucune trace. On
        # n'ecrit PAS error.txt ici (reorganize_outputs.py supprimerait l'arbre), mais
        # dating_error.txt, qu'il preserve et signale.
        cat date_a3m.err >&2
        {
          echo "[DATE_A3M] date_by_two_msa.py failed for ${gene}/${event}"
          tail -n 40 date_a3m.err
        } > "\${gene_folder}/\${shire_dir}/dating_error.txt"
      }
    cat date_a3m.err >&2 || true
  else
    echo "[WARN] A3M dating skipped (missing ali_* or table)." >&2
    mkdir -p "\${gene_folder}/\${shire_dir}"
    echo "[DATE_A3M] skipped: missing alt_ali.fasta, can_ali.fasta or s_exon_table.csv" \
      > "\${gene_folder}/\${shire_dir}/dating_error.txt"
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

  input:
    tuple val(gene), val(event), path(a3m_done)

  output:
    tuple val(gene), val(event), path("reorganize.done")

  script:
  // Everything the run was given, recorded next to its outputs as parameters.txt.
  def run_params = groovy.json.JsonOutput.toJson([
    shire_version         : workflow.manifest.version,
    start_from            : params.start_from,
    msa_can               : params.msa_can,
    msa_alt               : params.msa_alt,
    msa_input_path        : params.msa_input_path,
    filter_evalue         : params.filter_evalue,
    filter_bit            : params.filter_bit,
    filter_bit_res        : params.filter_bit_res,
    all_path              : params.all_path,
    all_path_and_filter   : params.all_path_and_filter,
    lvl_filter_del        : params.lvl_filter_del,
    absence_flancs_adjacents : params.absence_flancs_adjacents,
    assign                : params.assign,
    vote_kl_thr           : params.vote_kl_thr,
    vote_floor            : params.vote_floor,
    vote_mincov           : params.vote_mincov,
    vote_min_agree        : params.vote_min_agree,
    vote_agree_frac       : params.vote_agree_frac,
    treshold_softmax      : params.treshold_softmax,
    reconstruction_method : reconstruction_method,
    timetree_dir          : params.timetree_dir,
    ott_dir               : params.ott_dir,
  ])
  """
  set -euo pipefail

  if [ "\$(basename "${params.output_base}")" != "${gene}" ] || [ ! -d "${params.output_base}/thoraxe" ]; then
    echo "[ERROR] --output_base must be the '${gene}' folder containing thoraxe/ (got: ${params.output_base})" >&2
    exit 1
  fi

  cat > run_params.json <<'SHIRE_PARAMS'
${run_params}
SHIRE_PARAMS

  python3 -u "${projectDir}/reorganize_outputs.py" \
    --gene "${gene}" \
    --event "${event}" \
    --output_base "${params.output_base}" \
    --mode "${params.mode}" \
    --params-json run_params.json \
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

  // --stop_after transcripts: the query FASTAs are the deliverable. Build the
  // MSAs outside, then run again with --msa_can/--msa_alt.
  if( stop_after == 'transcripts' ) {
    tr_ch.view { gene, event, locus, can_id, alt_id, done ->
      "[PREPARE] ${gene}/${event}: query FASTA under ${params.output_base}/Shire/${event}/fastas_for_query/{${expected_labels.join(',')}}/transcript.fasta"
    }
  }
  else {

  def pre_align_ch
  if( start_mode == 'align' || start_mode == 'dates' || has_msa_input ) {
    pre_align_ch = tr_ch
  } else {
    def stage_inputs_ch = tr_ch.flatMap { gene, event, locus, can_id, alt_id, done ->
      expected_labels.collect { label ->
        tuple(gene, event, locus, can_id, alt_id, label, msa_for_label[label], done)
      }
    }

    def staged_ch = STAGE_MSA(stage_inputs_ch)

    pre_align_ch = staged_ch
      .map { gene, event, locus, can_id, alt_id, label, done ->
        tuple([gene, event, locus, can_id, alt_id], label, done)
      }
      .groupTuple()
      .map { key, labels, done_files ->
        def expected = (expected_labels as Set)
        def observed = (labels as Set)
        if( observed != expected ) {
          error "Staged MSA labels mismatch for ${key}: expected=${expected} observed=${observed}"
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
}
