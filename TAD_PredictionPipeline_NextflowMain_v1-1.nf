nextflow.enable.dsl=2

// Rewriter for C-Origami publishDir:
// turns "origami_chrN/<sample>/prediction/..." -> "prediction/..."
//def corigamiPublish = { name ->
//  def p = name.toString()
//  if( !p.startsWith('origami_') ) return null
//  def parts = p.tokenize('/')     // faster than split('/') and avoids regex
//  parts.size() >= 3 ? parts.drop(2).join('/') : null
//}

// ---------- safe fallbacks (CLI still overrides) ----------
params.input_pattern = params.input_pattern ?: './Input_BAMs/*.bam'
params.outdir        = params.outdir        ?: 'results'
params.chroms        = params.chroms        ?: 'chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19'
def chroms_csv = (params.chroms as String)

// -----------------------------
// Processes (bodies same as yours, with cpus fixes)
// -----------------------------

process BamChrAppend {
  publishDir "${params.outdir}/${sample}/bam_prep", mode: 'copy'
  cpus 2

  input:
    tuple val(sample), path(bam)

  output:
    tuple val(sample), path("${sample}.chr.bam"), emit: prepped_bam_ch

  script:
  """
  set -euo pipefail
  module load ${params.moduleLoad}
  bash "${params.BAM_prep_script}" \
    -i "${bam}" \
    -o "${sample}.chr.bam" \
    -t ${task.cpus}

  [ -f "${sample}.chr.bam.bai" ] || samtools index -@ ${task.cpus} "${sample}.chr.bam"
  """
}

process ATACFilterBam {
  publishDir "${params.outdir}/${sample}/bam_prep", mode: 'copy'
  cpus 4
  memory '16 GB'
  time '04:00:00'

  input:
    tuple val(sample), path(bam)

  output:
    tuple val(sample), path("${sample}.filtered.bam"), emit: filtered_bam_ch

  script:
  """
  set -euo pipefail
  module load ${params.moduleLoad}

  samtools index -@ ${task.cpus} "${bam}"

  # Build contig list excluding chrM
  CHROMS=\$(samtools view -H "${bam}" \\
    | awk '/^@SQ/{ match(\$0,/SN:([^\\t]+)/,a); if(a[1]!="chrM") printf "%s ",a[1] }')

  # MAPQ>=30, strip unmapped/secondary/QCfail/supplementary (0xB04), exclude chrM
  samtools view -@ ${task.cpus} -b -q 30 -F 0xB04 \\
    "${bam}" \${CHROMS} \\
    | samtools sort -@ ${task.cpus} -o "${sample}.nochrM.bam"
  samtools index -@ ${task.cpus} "${sample}.nochrM.bam"

  # Remove ENCODE blacklist regions
  bedtools intersect \\
    -v \\
    -abam "${sample}.nochrM.bam" \\
    -b "${params.mm10_blacklist_bed}" \\
    | samtools sort -@ ${task.cpus} -o "${sample}.filtered.bam"
  samtools index -@ ${task.cpus} "${sample}.filtered.bam"

  echo "[ATACFilterBam] ${sample} — reads after filtering:"
  samtools flagstat "${sample}.filtered.bam"

  rm -f "${sample}.nochrM.bam" "${sample}.nochrM.bam.bai"
  """
}

process MergeGroupBams {
  publishDir "${params.outdir}/${group}/bam_group", mode: 'copy'
  cpus 8

  input:
    tuple val(group), path(bams)

  output:
    tuple val(group), path("${group}.merged.bam"), emit: merged_group_bam_ch

  script:
  """
  set -euo pipefail
  module load ${params.moduleLoad}

  # Merge then sort+index
  samtools merge -@ ${task.cpus} -f ${group}.merged.unsorted.bam ${bams.join(' ')}
  samtools sort  -@ ${task.cpus} -o ${group}.merged.bam ${group}.merged.unsorted.bam
  rm -f ${group}.merged.unsorted.bam
  samtools index -@ ${task.cpus} ${group}.merged.bam
  """
}

process CountUsableReads {
  cpus 1

  input:
    tuple val(group), path(bam)

  output:
    tuple val(group), path(bam), stdout, emit: group_reads_ch

  script:
  """
  set -euo pipefail
  module load ${params.moduleLoad}

  samtools view -c -q ${params.ds_mapq} -F ${params.ds_exclude_flags} "${bam}"
  """
}

process DownsampleGroupBam {
  publishDir "${params.outdir}/${group}/bam_group", mode: 'copy'
  cpus 8

  input:
    tuple val(group), path(bam), val(n_reads), val(target_reads)

  output:
    tuple val(group), path("${group}.group_ds.bam"), emit: group_ds_bam_ch

  script:
  """
  set -euo pipefail
  module load ${params.moduleLoad}
  
  echo "[ds] group=${group} n_reads=${n_reads} target=${target_reads}"
  
  if [[ ${n_reads} -le ${target_reads} ]]; then
    cp "${bam}" "${group}.group_ds.bam"
  else
    prob=\$(python3 - <<PY
  n=${n_reads}
  t=${target_reads}
  print(t/float(n))
  PY
  )
  
    sarg=\$(python3 - <<PY
  seed=${params.ds_seed}
  p=float("${'$'}prob")
  print(f"{seed}.{int(p*1e6):06d}")
  PY
  )
  
    samtools view -@ ${task.cpus} -b -s "\$sarg" "${bam}" | \
      samtools sort -@ ${task.cpus} -o "${group}.group_ds.bam" -
  fi
  
  samtools index -@ ${task.cpus} "${group}.group_ds.bam"

  """
}

// ── Per-SAMPLE counterparts of CountUsableReads / DownsampleGroupBam ──────────
// Used to equalize each sample's ATAC depth BEFORE merging (C-Origami/maxATAC
// authors' recommendation). Separate process names because DSL2 forbids invoking
// the same process twice in one workflow (the group-level pair runs as stage 2).
process CountUsableReadsSample {
  cpus 1

  input:
    tuple val(sample), path(bam)

  output:
    tuple val(sample), path(bam), stdout, emit: sample_reads_ch

  script:
  """
  set -euo pipefail
  module load ${params.moduleLoad}

  samtools view -c -q ${params.ds_mapq} -F ${params.ds_exclude_flags} "${bam}"
  """
}

process DownsampleSampleBam {
  publishDir "${params.outdir}/downsample_per_sample", mode: 'copy'
  cpus 8

  input:
    tuple val(sample), path(bam), val(n_reads), val(target_reads)

  output:
    tuple val(sample), path("${sample}.sample_ds.bam"), emit: sample_ds_bam_ch

  script:
  """
  set -euo pipefail
  module load ${params.moduleLoad}

  echo "[ds-sample] sample=${sample} n_reads=${n_reads} target=${target_reads}"

  if [[ ${n_reads} -le ${target_reads} ]]; then
    echo "[ds-sample] ${sample}: ${n_reads} <= ${target_reads} — passthrough (no downsampling)"
    cp "${bam}" "${sample}.sample_ds.bam"
  else
    prob=\$(python3 - <<PY
  n=${n_reads}
  t=${target_reads}
  print(t/float(n))
  PY
  )

    sarg=\$(python3 - <<PY
  seed=${params.ds_seed}
  p=float("${'$'}prob")
  print(f"{seed}.{int(p*1e6):06d}")
  PY
  )

    samtools view -@ ${task.cpus} -b -s "\$sarg" "${bam}" | \
      samtools sort -@ ${task.cpus} -o "${sample}.sample_ds.bam" -
  fi

  samtools index -@ ${task.cpus} "${sample}.sample_ds.bam"
  """
}

process MaxATACPrepare {
  publishDir "${params.outdir}/${sample}/maxatac", mode: 'copy'
  cpus 8

  input:
    tuple val(sample), path(chr_bam)

  output:
    tuple val(sample), path("prepare"), emit: prep_ch

  script:
  """
  set -euo pipefail
  mkdir -p prepare

  BAM_ABS=\$(readlink -f "${chr_bam}")
  OUT_DIR="\$(pwd)/prepare"

  mamba activate ${params.maxATAC_mamba_environment}
  module load ${params.moduleLoad}
  bash ${params.maxATAC_prepare_script} \
    -s ${sample} \
    -b "\$BAM_ABS" \
    -o "\$OUT_DIR" \
    -t ${task.cpus} \
    -C "${chroms_csv}"
  touch prepare/.done_prepare
  """
}

process MaxATACPredictChrom {
  publishDir "${params.outdir}/${sample}/maxatac/predict/${chrom}", mode: 'copy',
             saveAs: { fn -> fn.startsWith('predict_') ? fn : null }
  cpus 4

  input:
    tuple val(sample), path(prep_dir)
    each chrom

  output:
    tuple val(sample), val(chrom), path(prep_dir), path("predict_${chrom}"), emit: pred_ch

  script:
  """
  set -euo pipefail
  mkdir -p predict_${chrom}
  
  PREP_ABS=\$(readlink -f "${prep_dir}")
  OUT_DIR="\$(pwd)/predict_${chrom}"

  mamba activate ${params.maxATAC_mamba_environment}
  module load ${params.moduleLoad}

  SIGNAL="\$PREP_ABS/${sample}${params.corigami_atac_suffix}"
  [[ -f "\$SIGNAL" ]] || { echo "[error] minmax01 signal not found: \$SIGNAL"; exit 1; }

  bash ${params.maxATAC_predict_script} \
    -s ${sample} \
    -c ${chrom} \
    -i "\$PREP_ABS" \
    -o "\$OUT_DIR" \
    -t ${task.cpus} \
    -d ${params.maxatac_data_dir} \
    --signal "\$SIGNAL"
  touch predict_${chrom}/.done_predict
  """
}

process MaxATACBenchmark {
  publishDir "${params.outdir}/${sample}/maxatac", mode: 'copy'
  cpus 2

  input:
    tuple val(sample), path(prep_dir), val(pred_dirs)    // <-- add prep_dir here

  output:
    tuple val(sample), path("benchmark"), emit: bench_ch

  script:
  def atac_name   = params.bench_atac_name ?: "${sample}_IS_slop20_RP20M_minmax01.bw"
  def tf_name     = params.benchmark_tf     ?: 'CTCF'
  def chroms_b    = params.benchmark_chroms ?: chroms_csv
  def threshold   = params.atac_threshold   ?: 0.30
  def bl_bed      = params.mm10_blacklist_bed
  def chrom_sizes = params.corigami_chrom_sizes
  """
  set -euo pipefail
  mkdir -p benchmark

  # Make prep dir absolute and build ATAC path from it
  PREP_ABS=\$(readlink -f "${prep_dir}")
  ATAC="\$PREP_ABS/${atac_name}"

  # Write one prediction directory per line (use Groovy-expanded list)
  cat > benchmark/${sample}.pred_dirs.txt <<'LIST'
${pred_dirs.collect{ it.toString() }.join('\n')}
LIST
  listfile="benchmark/${sample}.pred_dirs.txt"

  [[ -f "\$ATAC" ]] || { echo "[error] ATAC not found: \$ATAC"; exit 1; }

  mamba activate ${params.maxATAC_mamba_environment}
  module load ${params.moduleLoad}
  bash ${params.maxATAC_sampled_pred_benchmark_script} \
    -s ${sample} \
    -l "\$listfile" \
    -o benchmark \
    -a "\$ATAC" \
    -b ${bl_bed} \
    -c ${chrom_sizes} \
    -f ${tf_name} \
    -C "${chroms_b}" \
    -t ${threshold}

  touch benchmark/.done_benchmark
  """
}

process TOBIASCorrect {
  publishDir "${params.outdir}/${group}/tobias", mode: 'copy'
  cpus 8
  memory '32 GB'
  time '06:00:00'

  input:
    tuple val(group), path(bam)

  output:
    tuple val(group), path("${group}_corrected.bw"), emit: corrected_bw_ch

  script:
  """
  set -euo pipefail
  mamba activate ${params.tobias_mamba_environment}
  module load ${params.moduleLoad}

  # Ensure index is present in the work directory
  samtools index -@ ${task.cpus} "${bam}"

  TOBIAS ATACorrect \\
    --bam "${bam}" \\
    --genome "${params.mm10_fasta}" \\
    --peaks "${params.tobias_peaks_bed}" \\
    --outdir . \\
    --cores ${task.cpus}

  # ATACorrect writes <bam_stem>_corrected.bw; normalise to <group>_corrected.bw
  CORRECTED=\$(ls *_corrected.bw 2>/dev/null | head -1)
  [[ -f "\$CORRECTED" ]] || { echo "[error] ATACorrect produced no corrected bigWig"; exit 1; }
  mv "\$CORRECTED" "${group}_corrected.bw"
  """
}

process TOBIASScore {
  publishDir "${params.outdir}/${group}/tobias", mode: 'copy'
  cpus 4
  memory '16 GB'
  time '04:00:00'

  input:
    tuple val(group), path(corrected_bw)

  output:
    tuple val(group), path("${group}_footprint.bw"), emit: fp_score_ch

  script:
  """
  set -euo pipefail
  mamba activate ${params.tobias_mamba_environment}
  module load ${params.moduleLoad}

  TOBIAS ScoreBigwig \\
    --signal "${corrected_bw}" \\
    --regions "${params.tobias_peaks_bed}" \\
    --output "${group}_footprint.bw" \\
    --cores ${task.cpus}
  """
}

process FootprintCompare {
  publishDir "${params.outdir}/${params.hic_viz_outdir}/${sample_a}_vs_${sample_b}", mode: 'copy'
  cpus 4
  memory '16 GB'
  time '02:00:00'

  input:
    tuple val(sample_a), val(sample_b), path(fp_a), path(fp_b)

  output:
    tuple val(sample_a), val(sample_b),
          path("${sample_a}_vs_${sample_b}.FP_log2ratio.bw"), emit: diff_fp_ch

  script:
  """
  set -euo pipefail
  mamba activate ${params.deeptools_mamba_environment}
  module load ${params.moduleLoad}

  bigwigCompare \\
    -b1 "${fp_a}" \\
    -b2 "${fp_b}" \\
    --operation log2 \\
    --pseudocount 0.01 \\
    -p ${task.cpus} \\
    -o "${sample_a}_vs_${sample_b}.FP_log2ratio.bw"
  """
}

process TOBIASBINDetect {
  publishDir "${params.outdir}/${params.hic_viz_outdir}/${sample_a}_vs_${sample_b}/tobias_bindetect", mode: 'copy'
  cpus 8
  memory '32 GB'
  time '08:00:00'

  input:
    tuple val(sample_a), val(sample_b), path(fp_bw_a), path(fp_bw_b)

  output:
    tuple val(sample_a), val(sample_b),
          path("${sample_a}_CTCF_binding.bw"),
          path("${sample_b}_CTCF_binding.bw"),
          emit: bindetect_bw_ch

  script:
  """
  set -euo pipefail
  mamba activate ${params.tobias_mamba_environment}
  module load ${params.moduleLoad}

  awk 'BEGIN{OFS="\\t"} /^[^#]/ { if (\$1=="MT") \$1="chrM"; else if (\$1 !~ /^chr/ && \$1 !~ /\\./) \$1="chr"\$1 } {print}' \\
    "${params.tobias_peaks_bed}" \\
    | grep -E '^chr([0-9]+|X|Y)\\b' > peaks_chr.bed

  TOBIAS BINDetect \\
    --motifs "${params.tobias_ctcf_motif}" \\
    --signals "${fp_bw_a}" "${fp_bw_b}" \\
    --genome "${params.mm10_fasta}" \\
    --peaks peaks_chr.bed \\
    --cond_names "${sample_a}" "${sample_b}" \\
    --outdir bindetect_out \\
    --cores ${task.cpus}

  # BINDetect writes: bindetect_out/<TF>/beds/<TF>_<cond>_bound.bed
  #                   bindetect_out/<TF>/beds/<TF>_<cond>_unbound.bed
  # Merge bound + unbound sites for each condition, extract binding score (col 5),
  # and convert to bigWig via pyBigWig (available in TOBIAS env).

  CHROM_SIZES="${params.corigami_chrom_sizes}"

  for COND in "${sample_a}" "${sample_b}"; do
    BOUND=\$(find bindetect_out -name "*_\${COND}_bound.bed"   | head -1 || true)
    UNBOUND=\$(find bindetect_out -name "*_\${COND}_unbound.bed" | head -1 || true)

    [[ -n "\$BOUND"   && -f "\$BOUND"   ]] || { echo "[warn] No bound BED for \${COND}"; BOUND=/dev/null; }
    [[ -n "\$UNBOUND" && -f "\$UNBOUND" ]] || { echo "[warn] No unbound BED for \${COND}"; UNBOUND=/dev/null; }

    # Build bedGraph: chr start end binding_score (col 5)
    cat "\$BOUND" "\$UNBOUND" \\
      | awk 'NF>=5 && \$1!~/^#/ {print \$1"\\t"\$2"\\t"\$3"\\t"\$5}' \\
      | sort -k1,1 -k2,2n \\
      > \${COND}.bdg

    # bedGraph → bigWig
    python3 - "\${COND}.bdg" "\${COND}_CTCF_binding.bw" "\$CHROM_SIZES" <<'PY'
import sys
from collections import defaultdict
import pyBigWig

bdg, out_bw, cs_file = sys.argv[1], sys.argv[2], sys.argv[3]

chrom_sizes = {}
with open(cs_file) as f:
    for line in f:
        parts = line.strip().split()
        if len(parts) >= 2:
            chrom_sizes[parts[0]] = int(parts[1])

by_chrom = defaultdict(list)
with open(bdg) as f:
    for line in f:
        p = line.strip().split()
        if len(p) >= 4 and p[0] in chrom_sizes:
            by_chrom[p[0]].append((int(p[1]), int(p[2]), float(p[3])))

bw = pyBigWig.open(out_bw, 'w')
bw.addHeader(sorted(chrom_sizes.items()))
for chrom in sorted(by_chrom.keys()):
    entries = sorted(by_chrom[chrom])
    bw.addEntries(
        [chrom] * len(entries),
        [r[0] for r in entries],
        ends=[r[1] for r in entries],
        values=[r[2] for r in entries]
    )
bw.close()
print(f"[bdg2bw] Wrote {out_bw}")
PY
  done
  """
}

process BigwigCompare {
  publishDir "${params.outdir}/${params.hic_viz_outdir}/${sample_a}_vs_${sample_b}", mode: 'copy'
  cpus 4
  memory '16 GB'
  time '02:00:00'

  input:
    tuple val(sample_a), val(sample_b), path(prep_a, stageAs: 'prepare_a'), path(prep_b, stageAs: 'prepare_b')

  output:
    tuple val(sample_a), val(sample_b),
          path("${sample_a}_vs_${sample_b}.ATAC_log2ratio.bw"), emit: diff_bw_ch

  script:
  def atac_a_name = "${sample_a}${params.corigami_atac_suffix}"
  def atac_b_name = "${sample_b}${params.corigami_atac_suffix}"
  """
  set -euo pipefail
  mamba activate ${params.deeptools_mamba_environment}
  module load ${params.moduleLoad}

  ATAC_A="\$(readlink -f "${prep_a}")/${atac_a_name}"
  ATAC_B="\$(readlink -f "${prep_b}")/${atac_b_name}"

  [[ -f "\$ATAC_A" ]] || { echo "[error] ATAC not found: \$ATAC_A"; exit 1; }
  [[ -f "\$ATAC_B" ]] || { echo "[error] ATAC not found: \$ATAC_B"; exit 1; }

  # ΔATAC = log2(A/B), but quantile-normalized genome-wide FIRST so a FRiP /
  # library-complexity difference between conditions (CellTypeB vs CellTypeA) can't
  # manufacture a pervasive, locus-independent offset. maxATAC RP20M/minmax01
  # normalizes each sample on its own; two samples with different FRiP still
  # have different value DISTRIBUTIONS at equal depth, which a naive
  # bigwigCompare log2 reads as a genome-wide bias. QN matches the two
  # distributions (preserving per-bin rank) before the ratio.
  # NOTE: this touches ONLY the comparison/display track. The C-Origami model
  # inputs are the same maxATAC bigWigs read straight from the prepare dir by
  # COrigamiPredictChrom — they are NOT modified here and stay in-distribution.
  python3 ${params.atac_qn_script} \\
    "\$ATAC_A" "\$ATAC_B" \\
    "${sample_a}_vs_${sample_b}.ATAC_log2ratio.bw" \\
    --bin ${params.atac_qn_bin_size} \\
    --pseudocount ${params.atac_qn_pseudocount}
  """
}

process BigwigCompareReplicate {
  publishDir "${params.outdir}/${params.hic_viz_outdir}/${sample_a}_vs_${sample_b}", mode: 'copy'
  cpus 4
  memory '16 GB'
  time '02:00:00'

  input:
    tuple val(sample_a), val(sample_b), path(prep_a, stageAs: 'prepare_a'), path(prep_b, stageAs: 'prepare_b')

  output:
    tuple val(sample_a), val(sample_b),
          path("${sample_a}_vs_${sample_b}.ATAC_log2ratio.bw"), emit: diff_bw_ch

  script:
  def atac_a_name = "${sample_a}${params.corigami_atac_suffix}"
  def atac_b_name = "${sample_b}${params.corigami_atac_suffix}"
  """
  set -euo pipefail
  mamba activate ${params.deeptools_mamba_environment}
  module load ${params.moduleLoad}

  ATAC_A="\$(readlink -f "${prep_a}")/${atac_a_name}"
  ATAC_B="\$(readlink -f "${prep_b}")/${atac_b_name}"

  [[ -f "\$ATAC_A" ]] || { echo "[error] ATAC not found: \$ATAC_A"; exit 1; }
  [[ -f "\$ATAC_B" ]] || { echo "[error] ATAC not found: \$ATAC_B"; exit 1; }

  # ΔATAC = log2(A/B) with genome-wide quantile normalization first — same
  # FRiP-robust treatment as the group-level BigwigCompare (see note there).
  # Model-input tracks are untouched; this is the replicate-QC comparison only.
  python3 ${params.atac_qn_script} \\
    "\$ATAC_A" "\$ATAC_B" \\
    "${sample_a}_vs_${sample_b}.ATAC_log2ratio.bw" \\
    --bin ${params.atac_qn_bin_size} \\
    --pseudocount ${params.atac_qn_pseudocount}
  """
}

process COrigamiPredictChrom {
  publishDir "${params.outdir}/${sample}/corigami", mode: 'copy'
//  publishDir "${params.outdir}/${sample}/corigami/${chrom}", mode: 'copy', pattern: "origami_${chrom}/**", saveAs: corigamiPublish 
  cpus 2

  input:
    tuple val(sample), val(chrom), path(prep_dir), path(maxatac_pred_dir)

  output:
    tuple val(sample), val(chrom), path("origami_${chrom}"), emit: origami_ch

  script:
  def atac_name = params.corigami_atac_name ?: (params.corigami_atac_suffix ? "${sample}${params.corigami_atac_suffix}" : "${sample}_IS_slop20_RP20M_minmax01.bw")
  def ctcf_name = params.corigami_ctcf_name ?: (params.corigami_ctcf_suffix ? "${sample}${params.corigami_ctcf_suffix}" : "${sample}_CTCF.bw")
  def cs        = params.corigami_chrom_sizes
  def seq_dir   = params.corigami_seq_dir
  def model     = params.corigami_model_ckpt
  def win       = params.corigami_win   ?: 2097152
  def step      = params.corigami_step  ?: win
  """
  set -euo pipefail
  mkdir -p origami_${chrom}

  PREP_ABS=\$(readlink -f "${prep_dir}")
  PRED_ABS=\$(readlink -f "${maxatac_pred_dir}")

  ATAC="\$PREP_ABS/${atac_name}"
  CTCF="\$PRED_ABS/${ctcf_name}"

  echo "[corigami] ATAC=\$ATAC"
  echo "[corigami] CTCF=\$CTCF"

  [[ -f "\$ATAC" ]] || { echo "[error] ATAC not found: \$ATAC"; exit 1; }
  [[ -f "\$CTCF" ]] || { echo "[error] CTCF not found: \$CTCF"; exit 1; }

  export SAMPLE="${sample}"
  export OUT="origami_${chrom}"
  export CS="${cs}"
  export SEQ_DIR="${seq_dir}"
  export MODEL="${model}"
  export ATAC="\$ATAC"
  export CTCF="\$CTCF"
  export WIN="${win}"
  export STEP="${step}"

  mamba activate ${params.Corigami_mamba_environment}
  module load ${params.moduleLoad}
  bash ${params.C_Origami_predict_script} ${chrom}

  # Verify C-Origami actually wrote npy output: origami_<chrom>/<sample>/prediction/npy/
  NPY_DIR="origami_${chrom}/${sample}/prediction/npy"
  if [[ ! -d "\$NPY_DIR" ]]; then
    echo "[error] C-Origami produced no npy directory at \$NPY_DIR" >&2
    echo "[error] Tree under origami_${chrom}/:" >&2
    find "origami_${chrom}" -maxdepth 4 >&2 || true
    exit 1
  fi
  NPY_COUNT=\$(find "\$NPY_DIR" -name "*.npy" | wc -l)
  if [[ \$NPY_COUNT -eq 0 ]]; then
    echo "[error] C-Origami produced no .npy files in \$NPY_DIR" >&2
    exit 1
  fi
  echo "[corigami] ${chrom} produced \$NPY_COUNT npy files in \$NPY_DIR"

  touch origami_${chrom}/.done_corigami
  """
}

// ── Replicate-level aliases (identical bodies; separate process names avoid
//    DSL2 channel-mixing when the group-level processes are also active) ────────

process MaxATACPrepareReplicate {
  publishDir "${params.outdir}/${sample}/maxatac_replicate", mode: 'copy'
  cpus 8

  input:
    tuple val(sample), path(chr_bam)

  output:
    tuple val(sample), path("prepare"), emit: prep_ch

  script:
  """
  set -euo pipefail
  mkdir -p prepare

  BAM_ABS=\$(readlink -f "${chr_bam}")
  OUT_DIR="\$(pwd)/prepare"

  mamba activate ${params.maxATAC_mamba_environment}
  module load ${params.moduleLoad}
  bash ${params.maxATAC_prepare_script} \
    -s ${sample} \
    -b "\$BAM_ABS" \
    -o "\$OUT_DIR" \
    -t ${task.cpus} \
    -C "${chroms_csv}"
  touch prepare/.done_prepare
  """
}

process MaxATACPredictChromReplicate {
  publishDir "${params.outdir}/${sample}/maxatac_replicate/predict/${chrom}", mode: 'copy',
             saveAs: { fn -> fn.startsWith('predict_') ? fn : null }
  cpus 4

  input:
    tuple val(sample), path(prep_dir)
    each chrom

  output:
    tuple val(sample), val(chrom), path(prep_dir), path("predict_${chrom}"), emit: pred_ch

  script:
  """
  set -euo pipefail
  mkdir -p predict_${chrom}

  PREP_ABS=\$(readlink -f "${prep_dir}")
  OUT_DIR="\$(pwd)/predict_${chrom}"

  mamba activate ${params.maxATAC_mamba_environment}
  module load ${params.moduleLoad}

  SIGNAL="\$PREP_ABS/${sample}${params.corigami_atac_suffix}"
  [[ -f "\$SIGNAL" ]] || { echo "[error] minmax01 signal not found: \$SIGNAL"; exit 1; }

  bash ${params.maxATAC_predict_script} \
    -s ${sample} \
    -c ${chrom} \
    -i "\$PREP_ABS" \
    -o "\$OUT_DIR" \
    -t ${task.cpus} \
    -d ${params.maxatac_data_dir} \
    --signal "\$SIGNAL"
  touch predict_${chrom}/.done_predict
  """
}

process COrigamiPredictChromReplicate {
  publishDir "${params.outdir}/${sample}/corigami_replicate", mode: 'copy'
  cpus 2

  input:
    tuple val(sample), val(chrom), path(prep_dir), path(maxatac_pred_dir)

  output:
    tuple val(sample), val(chrom), path("origami_${chrom}"), emit: origami_ch

  script:
  def atac_name = params.corigami_atac_name ?: (params.corigami_atac_suffix ? "${sample}${params.corigami_atac_suffix}" : "${sample}_IS_slop20_RP20M_minmax01.bw")
  def ctcf_name = params.corigami_ctcf_name ?: (params.corigami_ctcf_suffix ? "${sample}${params.corigami_ctcf_suffix}" : "${sample}_CTCF.bw")
  def cs        = params.corigami_chrom_sizes
  def seq_dir   = params.corigami_seq_dir
  def model     = params.corigami_model_ckpt
  def win       = params.corigami_win   ?: 2097152
  def step      = params.corigami_step  ?: win
  """
  set -euo pipefail
  mkdir -p origami_${chrom}

  PREP_ABS=\$(readlink -f "${prep_dir}")
  PRED_ABS=\$(readlink -f "${maxatac_pred_dir}")

  ATAC="\$PREP_ABS/${atac_name}"
  CTCF="\$PRED_ABS/${ctcf_name}"

  echo "[corigami-rep] ATAC=\$ATAC"
  echo "[corigami-rep] CTCF=\$CTCF"

  [[ -f "\$ATAC" ]] || { echo "[error] ATAC not found: \$ATAC"; exit 1; }
  [[ -f "\$CTCF" ]] || { echo "[error] CTCF not found: \$CTCF"; exit 1; }

  export SAMPLE="${sample}"
  export OUT="origami_${chrom}"
  export CS="${cs}"
  export SEQ_DIR="${seq_dir}"
  export MODEL="${model}"
  export ATAC="\$ATAC"
  export CTCF="\$CTCF"
  export WIN="${win}"
  export STEP="${step}"

  mamba activate ${params.Corigami_mamba_environment}
  module load ${params.moduleLoad}
  bash ${params.C_Origami_predict_script} ${chrom}

  # Verify C-Origami actually wrote npy output: origami_<chrom>/<sample>/prediction/npy/
  NPY_DIR="origami_${chrom}/${sample}/prediction/npy"
  if [[ ! -d "\$NPY_DIR" ]]; then
    echo "[error] C-Origami produced no npy directory at \$NPY_DIR" >&2
    echo "[error] Tree under origami_${chrom}/:" >&2
    find "origami_${chrom}" -maxdepth 4 >&2 || true
    exit 1
  fi
  NPY_COUNT=\$(find "\$NPY_DIR" -name "*.npy" | wc -l)
  if [[ \$NPY_COUNT -eq 0 ]]; then
    echo "[error] C-Origami produced no .npy files in \$NPY_DIR" >&2
    exit 1
  fi
  echo "[corigami-rep] ${chrom} produced \$NPY_COUNT npy files in \$NPY_DIR"

  touch origami_${chrom}/.done_corigami
  """
}

// -----------------------------------------------------------------------
// Per-replicate Hi-C tile averaging (manuscript-faithful).
//
// Replaces the merge → downsample → maxATAC → C.Origami output for the
// heatmap viz. Each replicate runs the full per-rep chain
// (MaxATACPrepareReplicate → MaxATACPredictChromReplicate →
// COrigamiPredictChromReplicate), so each enters the average already
// normalized (maxATAC RP20M internally). Per-tile npy matrices are
// element-wise averaged across replicates, and written back in the SAME
// on-disk layout as COrigamiPredictChrom (origami_<chrom>/<group>/prediction/
// npy/<chrom>_<start>.npy) so HiCTileVizCompare / HiCTileVizROI /
// HiCLaminaAB consume them unchanged.
//
// Why: the C.Origami author's downsampling recommendation enforces a
// consistent depth on the model input — that's correct for a single
// prediction, but applying it to a *merged* multi-replicate BAM
// equalizes group depth at the cost of compressing between-group
// signal differences. Predicting per replicate and averaging *after*
// independent normalization preserves between-group contrast and
// matches the manuscript's 'average of N replicates' methodology.
// -----------------------------------------------------------------------
process COrigamiTilesGroupAvg {
  publishDir "${params.outdir}/${group}/corigami_group_avg", mode: 'copy'
  cpus 2
  memory '8 GB'
  time '00:30:00'

  input:
    tuple val(group), val(chrom), val(samples), path(rep_origami_dirs, stageAs: 'rep_*')

  output:
    tuple val(group), val(chrom), path("origami_${chrom}"), emit: origami_avg_ch

  script:
  """
  set -euo pipefail
  module load ${params.moduleLoad}
  mamba activate ${params.deeptools_mamba_environment}

  # Sample names in the same order as groupTuple emitted them (parallel to rep_*/).
  cat > samples.txt <<SAMPLES_EOF
${samples.join('\n')}
SAMPLES_EOF

  mkdir -p origami_${chrom}/${group}/prediction/npy

  python3 - <<'PY'
import glob, os, sys
from collections import defaultdict
import numpy as np

chrom = "${chrom}"
group = "${group}"

with open("samples.txt") as fh:
    samples = [line.strip() for line in fh if line.strip()]
n_reps = len(samples)
if n_reps == 0:
    sys.exit("[corigami-avg] no samples for this (group, chrom)")

# Nextflow names staged dirs rep_1, rep_2, ... for multi-element inputs, but a
# single-replicate group collapses the stageAs wildcard to just "rep_" (empty
# index). Parse the index tolerantly so n_reps==1 groups don't crash on int('').
def _rep_idx(s):
    tail = s.split("_", 1)[1] if "_" in s else ""
    return int(tail) if tail.isdigit() else 0
rep_dirs = sorted(glob.glob("rep_*"), key=_rep_idx)
if len(rep_dirs) != n_reps:
    sys.exit(f"[corigami-avg] {len(rep_dirs)} rep_* dirs but {n_reps} samples — "
             "groupTuple order mismatch")

# tile_name -> list of (sample, path_to_npy) for every replicate that produced it
tile_paths = defaultdict(list)
for sample, rep_dir in zip(samples, rep_dirs):
    npy_dir = os.path.join(rep_dir, sample, "prediction", "npy")
    if not os.path.isdir(npy_dir):
        cands = glob.glob(os.path.join(rep_dir, "*", "prediction", "npy"))
        if not cands:
            sys.exit(f"[corigami-avg] no prediction/npy under {rep_dir} for {sample}")
        npy_dir = cands[0]
    for f in glob.glob(os.path.join(npy_dir, f"{chrom}_*.npy")):
        tile_paths[os.path.basename(f)].append((sample, f))

if not tile_paths:
    sys.exit(f"[corigami-avg] no {chrom}_*.npy files across {n_reps} replicates")

out_dir = f"origami_{chrom}/{group}/prediction/npy"
os.makedirs(out_dir, exist_ok=True)

n_full = 0
for tile_name in sorted(tile_paths):
    files = tile_paths[tile_name]
    if len(files) != n_reps:
        present = sorted(s for s, _ in files)
        missing = [s for s in samples if s not in present]
        print(f"[corigami-avg] {tile_name}: {len(files)}/{n_reps} reps available "
              f"(missing: {missing})", flush=True)
    else:
        n_full += 1
    arrs = [np.load(p) for _, p in files]
    shapes = {a.shape for a in arrs}
    if len(shapes) != 1:
        sys.exit(f"[corigami-avg] {tile_name}: shape mismatch across reps: {shapes}")
    mean_arr = np.mean(np.stack(arrs, axis=0), axis=0).astype(arrs[0].dtype, copy=False)
    np.save(os.path.join(out_dir, tile_name), mean_arr)

print(f"[corigami-avg] group={group} chrom={chrom}: wrote {len(tile_paths)} tiles "
      f"({n_full} with full {n_reps}-rep coverage)", flush=True)
PY

  touch origami_${chrom}/.done_corigami_group_avg
  """
}

process HiCTileVizCompare {
  publishDir "${params.outdir}/${params.hic_viz_outdir}/${sample_a}_vs_${sample_b}/${chrom}", mode: 'copy'
  cpus 16
  memory '30 GB'
  time '02:00:00'

  input:
    tuple val(sample_a), val(sample_b), val(chrom),
          path(origami_a,  stageAs: 'origami_a'),
          path(prep_a,     stageAs: 'prep_a'),
          path(pred_a,     stageAs: 'pred_a'),
          path(origami_b,  stageAs: 'origami_b'),
          path(prep_b,     stageAs: 'prep_b'),
          path(pred_b,     stageAs: 'pred_b'),
          path(diff_bw),
          path(fp_a,       stageAs: 'fp_a.bw'),
          path(fp_b,       stageAs: 'fp_b.bw'),
          path(fp_diff_bw, stageAs: 'fp_diff.bw'),
          path(peaks_bw_a, stageAs: 'peaks_a.bw'),
          path(peaks_bw_b, stageAs: 'peaks_b.bw')

  output:
    path("viz_out"), emit: viz_out

  script:
  def sxs_arg = params.hic_viz_also_side_by_side ? '--also-side-by-side' : ''
  def qn_arg  = params.hic_viz_qn_matrices ? '--qn-matrices' : ''
  """
  set -euo pipefail
  module load ${params.moduleLoad}
  mamba activate ${params.deeptools_mamba_environment}

  # Resolve a bigWig by name within a directory.
  # Tries: 1) dir/name (flat)  2) dir/<stem>/<name> (maxATAC TF subdir layout)
  # 3) find fallback.  Fails with a listing of .bw files present if nothing found.
  resolve_bw() {
    local dir="\$1" name="\$2"
    local flat="\${dir}/\${name}"
    [[ -f "\$flat" ]] && echo "\$flat" && return 0
    local stem="\${name%.bw}"
    local deep="\${dir}/\${stem}/\${name}"
    [[ -f "\$deep" ]] && echo "\$deep" && return 0
    local hit
    hit=\$(find "\$dir" -maxdepth 3 -name "\$name" -print -quit 2>/dev/null || true)
    if [[ -n "\$hit" ]]; then echo "\$hit" && return 0; fi
    echo "[error] Could not find \${name} in \${dir}" >&2
    echo "[error] .bw files present:" >&2
    find "\$dir" -maxdepth 3 -name "*.bw" >&2 || true
    return 1
  }

  # C-Origami writes: origami_<chrom>/<sample>/prediction/npy/<chrom>_<start>.npy
  NPY_A="${origami_a}/${sample_a}/prediction/npy"
  NPY_B="${origami_b}/${sample_b}/prediction/npy"

  ATAC_A=\$(resolve_bw "${prep_a}" "${sample_a}${params.hic_viz_atac_suffix_a}")
  ATAC_B=\$(resolve_bw "${prep_b}" "${sample_b}${params.hic_viz_atac_suffix_b}")

  CTCF_A=\$(resolve_bw "${pred_a}" "${sample_a}${params.hic_viz_ctcf_suffix}")
  CTCF_B=\$(resolve_bw "${pred_b}" "${sample_b}${params.hic_viz_ctcf_suffix}")

  # Optional override for B (e.g. quantile matched)
  if [[ -n "${params.hic_viz_ctcf_override_b ?: ''}" ]]; then
    CTCF_B="${params.hic_viz_ctcf_override_b}"
  fi

  echo "[viz] NPY_A=\$NPY_A"
  echo "[viz] NPY_B=\$NPY_B"
  echo "[viz] ATAC_A=\$ATAC_A"
  echo "[viz] ATAC_B=\$ATAC_B"
  echo "[viz] CTCF_A=\$CTCF_A"
  echo "[viz] CTCF_B=\$CTCF_B"

  [[ -d "\$NPY_A" ]] || { echo "[error] missing \$NPY_A"; exit 1; }
  [[ -d "\$NPY_B" ]] || { echo "[error] missing \$NPY_B"; exit 1; }

  # Optional args: TOBIAS footprints and HOMER ATAC peaks (skipped when /dev/null placeholder)
  FP_ARGS=""
  [[ -s "${fp_a}"       ]] && FP_ARGS+=\" --ctcf-fp-bw ${fp_a}\"
  [[ -s "${fp_b}"       ]] && FP_ARGS+=\" --ctcf-fp-bw-b ${fp_b}\"
  [[ -s "${fp_diff_bw}" ]] && FP_ARGS+=\" --ctcf-fp-diff-bw ${fp_diff_bw}\"

  PEAKS_ARGS=""
  [[ -s "peaks_a.bw" ]] && PEAKS_ARGS+=" --peaks-bw peaks_a.bw"
  [[ -s "peaks_b.bw" ]] && PEAKS_ARGS+=" --peaks-bw-b peaks_b.bw"

  mkdir -p viz_out

  python3 ${params.hic_viz_script} \\
    --input "\$NPY_A" \\
    --input-b "\$NPY_B" \\
    --pattern "${chrom}_*.npy" \\
    --tile-width-bp 2097152 \\
    --cmap ${params.hic_viz_cmap} \\
    --label-a ${sample_a} --label-b ${sample_b} \\
    --ctcf-bw "\$CTCF_A" --atac-bw "\$ATAC_A" \\
    --ctcf-bw-b "\$CTCF_B" --atac-bw-b "\$ATAC_B" \\
    --tick-mb ${params.hic_viz_tick_mb} \\
    --color-a "${params.hic_viz_color_a}" \\
    --color-b "${params.hic_viz_color_b}" \\
    --atac-diff-bw "${diff_bw}" \\
    \${FP_ARGS} \${PEAKS_ARGS} \\
    --workers ${task.cpus} --colorbar \\
    ${sxs_arg} \\
    ${qn_arg} \\
    --output viz_out
  """
}

process HiCTileVizCompareReplicate {
  publishDir "${params.outdir}/${params.hic_viz_outdir}/${sample_a}_vs_${sample_b}/${chrom}", mode: 'copy'
  cpus 16
  memory '30 GB'
  time '02:00:00'

  input:
    tuple val(sample_a), val(sample_b), val(chrom),
          path(origami_a,  stageAs: 'origami_a'),
          path(prep_a,     stageAs: 'prep_a'),
          path(pred_a,     stageAs: 'pred_a'),
          path(origami_b,  stageAs: 'origami_b'),
          path(prep_b,     stageAs: 'prep_b'),
          path(pred_b,     stageAs: 'pred_b'),
          path(diff_bw),
          path(fp_a,       stageAs: 'fp_a.bw'),
          path(fp_b,       stageAs: 'fp_b.bw'),
          path(fp_diff_bw, stageAs: 'fp_diff.bw'),
          path(peaks_bw_a, stageAs: 'peaks_a.bw'),
          path(peaks_bw_b, stageAs: 'peaks_b.bw')

  output:
    path("viz_out"), emit: viz_out

  script:
  def sxs_arg = params.hic_viz_also_side_by_side ? '--also-side-by-side' : ''
  def qn_arg  = params.hic_viz_qn_matrices ? '--qn-matrices' : ''
  """
  set -euo pipefail
  module load ${params.moduleLoad}
  mamba activate ${params.deeptools_mamba_environment}

  resolve_bw() {
    local dir="\$1" name="\$2"
    local flat="\${dir}/\${name}"
    [[ -f "\$flat" ]] && echo "\$flat" && return 0
    local stem="\${name%.bw}"
    local deep="\${dir}/\${stem}/\${name}"
    [[ -f "\$deep" ]] && echo "\$deep" && return 0
    local hit
    hit=\$(find "\$dir" -maxdepth 3 -name "\$name" -print -quit 2>/dev/null || true)
    if [[ -n "\$hit" ]]; then echo "\$hit" && return 0; fi
    echo "[error] Could not find \${name} in \${dir}" >&2
    find "\$dir" -maxdepth 3 -name "*.bw" >&2 || true
    return 1
  }

  # C-Origami writes: origami_<chrom>/<sample>/prediction/npy/<chrom>_<start>.npy
  NPY_A="${origami_a}/${sample_a}/prediction/npy"
  NPY_B="${origami_b}/${sample_b}/prediction/npy"

  ATAC_A=\$(resolve_bw "${prep_a}" "${sample_a}${params.hic_viz_atac_suffix_a}")
  ATAC_B=\$(resolve_bw "${prep_b}" "${sample_b}${params.hic_viz_atac_suffix_b}")

  CTCF_A=\$(resolve_bw "${pred_a}" "${sample_a}${params.hic_viz_ctcf_suffix}")
  CTCF_B=\$(resolve_bw "${pred_b}" "${sample_b}${params.hic_viz_ctcf_suffix}")

  if [[ -n "${params.hic_viz_ctcf_override_b ?: ''}" ]]; then
    CTCF_B="${params.hic_viz_ctcf_override_b}"
  fi

  [[ -d "\$NPY_A" ]] || { echo "[error] missing \$NPY_A"; exit 1; }
  [[ -d "\$NPY_B" ]] || { echo "[error] missing \$NPY_B"; exit 1; }

  FP_ARGS=""
  [[ -s "${fp_a}"       ]] && FP_ARGS+=\" --ctcf-fp-bw ${fp_a}\"
  [[ -s "${fp_b}"       ]] && FP_ARGS+=\" --ctcf-fp-bw-b ${fp_b}\"
  [[ -s "${fp_diff_bw}" ]] && FP_ARGS+=\" --ctcf-fp-diff-bw ${fp_diff_bw}\"

  PEAKS_ARGS=""
  [[ -s "peaks_a.bw" ]] && PEAKS_ARGS+=" --peaks-bw peaks_a.bw"
  [[ -s "peaks_b.bw" ]] && PEAKS_ARGS+=" --peaks-bw-b peaks_b.bw"

  mkdir -p viz_out

  python3 ${params.hic_viz_script} \\
    --input "\$NPY_A" \\
    --input-b "\$NPY_B" \\
    --pattern "${chrom}_*.npy" \\
    --tile-width-bp 2097152 \\
    --cmap ${params.hic_viz_cmap} \\
    --label-a ${sample_a} --label-b ${sample_b} \\
    --ctcf-bw "\$CTCF_A" --atac-bw "\$ATAC_A" \\
    --ctcf-bw-b "\$CTCF_B" --atac-bw-b "\$ATAC_B" \\
    --tick-mb ${params.hic_viz_tick_mb} \\
    --color-a "${params.hic_viz_color_a}" \\
    --color-b "${params.hic_viz_color_b}" \\
    --atac-diff-bw "${diff_bw}" \\
    \${FP_ARGS} \${PEAKS_ARGS} \\
    --workers ${task.cpus} --colorbar \\
    ${sxs_arg} \\
    ${qn_arg} \\
    --output viz_out
  """
}

// -----------------------------------------------------------------------
// Region-of-interest zoom: same inputs as HiCTileVizCompare but restricted
// to a single tile and cropped to the ROI window defined in nextflow.config.
// Tile offset and within-tile start/end are derived from corigami_win and
// hic_viz_roi_start/end_bp at Nextflow evaluation time.
// -----------------------------------------------------------------------

// ── Cross-loci scale standardization: pre-pass ───────────────────────────────
// HiCROIScaleScan measures each ROI's QN'd Hi-C vmin/vmax and its ATAC/CTCF/ΔATAC
// window maxima (SAME QN+crop+query as a render, via --scan-scales-out), then
// HiCROIScaleReduce maxes them into one shared scale that every ROI figure uses.
// Only runs when params.hic_viz_standardize_scales is true.
process HiCROIScaleScan {
  tag "${roi.name}_${chrom}"
  cpus 2
  memory '8 GB'
  time '00:30:00'

  input:
    tuple val(roi), val(sample_a), val(sample_b), val(chrom),
          path(origami_a,  stageAs: 'origami_a'),
          path(prep_a,     stageAs: 'prep_a'),
          path(pred_a,     stageAs: 'pred_a'),
          path(origami_b,  stageAs: 'origami_b'),
          path(prep_b,     stageAs: 'prep_b'),
          path(pred_b,     stageAs: 'pred_b'),
          path(diff_bw),
          path(fp_a,       stageAs: 'fp_a.bw'),
          path(fp_b,       stageAs: 'fp_b.bw'),
          path(fp_diff_bw, stageAs: 'fp_diff.bw'),
          path(peaks_bw_a, stageAs: 'peaks_a.bw'),
          path(peaks_bw_b, stageAs: 'peaks_b.bw')

  output:
    path("${roi.name}.scales.json"), emit: scales

  script:
  def win             = params.corigami_win as long
  def roi_start       = roi.start_bp as long
  def roi_end         = roi.end_bp as long
  def roi_chrom       = roi.chrom
  def track_bins_arg  = (params.hic_viz_roi_track_bins ?: 0).toLong() > 0 \
                        ? "--track-bins ${params.hic_viz_roi_track_bins}" : ""
  def qn_arg          = params.hic_viz_qn_matrices ? '--qn-matrices' : ''
  def oe_arg          = params.hic_viz_oe ? '--hic-oe' : ''
  def roi_cmap        = params.hic_viz_oe ? params.hic_viz_oe_cmap : params.hic_viz_cmap
  """
  set -euo pipefail
  module load ${params.moduleLoad}
  mamba activate ${params.deeptools_mamba_environment}

  resolve_bw() {
    local dir="\$1" name="\$2"
    local flat="\${dir}/\${name}"
    [[ -f "\$flat" ]] && echo "\$flat" && return 0
    local stem="\${name%.bw}"
    local deep="\${dir}/\${stem}/\${name}"
    [[ -f "\$deep" ]] && echo "\$deep" && return 0
    local hit
    hit=\$(find "\$dir" -maxdepth 3 -name "\$name" -print -quit 2>/dev/null || true)
    if [[ -n "\$hit" ]]; then echo "\$hit" && return 0; fi
    echo "[error] Could not find \${name} in \${dir}" >&2
    return 1
  }

  NPY_A="${origami_a}/${sample_a}/prediction/npy"
  NPY_B="${origami_b}/${sample_b}/prediction/npy"

  ATAC_A=\$(resolve_bw "${prep_a}" "${sample_a}${params.hic_viz_atac_suffix_a}")
  ATAC_B=\$(resolve_bw "${prep_b}" "${sample_b}${params.hic_viz_atac_suffix_b}")
  CTCF_A=\$(resolve_bw "${pred_a}" "${sample_a}${params.hic_viz_ctcf_suffix}")
  CTCF_B=\$(resolve_bw "${pred_b}" "${sample_b}${params.hic_viz_ctcf_suffix}")
  if [[ -n "${params.hic_viz_ctcf_override_b ?: ''}" ]]; then
    CTCF_B="${params.hic_viz_ctcf_override_b}"
  fi

  [[ -d "\$NPY_A" ]] || { echo "[error] missing \$NPY_A"; exit 1; }
  [[ -d "\$NPY_B" ]] || { echo "[error] missing \$NPY_B"; exit 1; }

  # resolve the standard C-Origami tile that fully covers this ROI (same logic as
  # HiCTileVizROI: largest start <= ROI_START that still covers ROI_END)
  WIN=${win}; ROI_START=${roi_start}; ROI_END=${roi_end}; CHROM=${roi_chrom}
  TILE_START=-1; TILE_FILE=""
  for f in "\$NPY_A"/\${CHROM}_*.npy; do
    [[ -e "\$f" ]] || continue
    base=\$(basename "\$f"); s=\${base#\${CHROM}_}; s=\${s%.npy}
    [[ "\$s" =~ ^[0-9]+\$ ]] || continue
    if (( s <= ROI_START )) && (( s + WIN >= ROI_END )) && (( s > TILE_START )); then
      TILE_START=\$s; TILE_FILE="\$base"
    fi
  done
  if [[ -z "\$TILE_FILE" || "\$TILE_START" -lt 0 ]]; then
    echo "[error] no C-Origami tile in \$NPY_A covers \${CHROM}:\${ROI_START}-\${ROI_END}" >&2
    exit 1
  fi
  START_IN_TILE=\$(( ROI_START - TILE_START ))
  END_IN_TILE=\$(( ROI_END - TILE_START ))

  FP_ARGS=""
  [[ -s "${fp_a}"       ]] && FP_ARGS+=\" --ctcf-fp-bw ${fp_a}\"
  [[ -s "${fp_b}"       ]] && FP_ARGS+=\" --ctcf-fp-bw-b ${fp_b}\"
  [[ -s "${fp_diff_bw}" ]] && FP_ARGS+=\" --ctcf-fp-diff-bw ${fp_diff_bw}\"

  python3 ${params.hic_viz_script} \\
    --input "\$NPY_A" --input-b "\$NPY_B" \\
    --pattern "\$TILE_FILE" --tile-width-bp 2097152 \\
    --start \$START_IN_TILE --end \$END_IN_TILE \\
    --cmap ${roi_cmap} \\
    --label-a ${sample_a} --label-b ${sample_b} \\
    --ctcf-bw "\$CTCF_A" --atac-bw "\$ATAC_A" \\
    --ctcf-bw-b "\$CTCF_B" --atac-bw-b "\$ATAC_B" \\
    --atac-diff-bw "${diff_bw}" \\
    \${FP_ARGS} \\
    ${track_bins_arg} \\
    --workers 1 \\
    ${qn_arg} \\
    ${oe_arg} \\
    --scan-scales-out ${roi.name}.scales.json \\
    --output scan_tmp
  """
}

process HiCROIScaleReduce {
  publishDir "${params.outdir}/${params.hic_viz_roi_outdir}", mode: 'copy'
  cpus 1
  memory '2 GB'
  time '00:10:00'

  input:
    path(scan_jsons)

  output:
    path("shared_scales.json"), emit: shared

  script:
  """
  set -euo pipefail
  module load ${params.moduleLoad}
  mamba activate ${params.deeptools_mamba_environment}
  python3 - <<'PY'
import json, glob
vals = [json.load(open(f)) for f in glob.glob("*.scales.json")]
assert vals, "HiCROIScaleReduce: no *.scales.json inputs found"
out = {
    "vmin":        min(v["vmin"]        for v in vals),
    "vmax":        max(v["vmax"]        for v in vals),
    "atac_ymax":   max(v["atac_ymax"]   for v in vals),
    "ctcf_ymax":   max(v["ctcf_ymax"]   for v in vals),
    "diff_absmax": max(v["diff_absmax"] for v in vals),
}
json.dump(out, open("shared_scales.json", "w"), indent=2)
print("[reduce] shared scales across %d loci: %s" % (len(vals), out))
PY
  """
}

// -----------------------------------------------------------------------
// Manual cross-loci scale (bypass the scan/reduce auto-max). When
// params.hic_viz_manual_scales is true, the shared Hi-C vmin/vmax and the
// track y-ceilings are taken verbatim from the config instead of being
// measured from the data. This exists because the auto MAX is dragged up by
// the brightest locus (Cx3cr1) and by single hot pixels (max ~2x the p99),
// which washes a dimmer locus (Klf4) down to a fraction of the colorbar.
// Pinning vmax to a hand-tuned value lets every curated locus read on one
// common, legible scale. Emits the same shared_scales.json contract that
// HiCTileVizROI consumes, so no downstream change is needed.
process HiCScaleManual {
  publishDir "${params.outdir}/${params.hic_viz_roi_outdir}", mode: 'copy'
  cpus 1
  memory '1 GB'
  time '00:05:00'

  input:
    val trigger

  output:
    path("shared_scales.json"), emit: shared

  script:
  """
  set -euo pipefail
  module load ${params.moduleLoad}
  mamba activate ${params.deeptools_mamba_environment}
  python3 - <<'PY'
import json
out = {
    "vmin":        float(${params.hic_viz_manual_vmin}),
    "vmax":        float(${params.hic_viz_manual_vmax}),
    "atac_ymax":   float(${params.hic_viz_manual_atac_ymax}),
    "ctcf_ymax":   float(${params.hic_viz_manual_ctcf_ymax}),
    "diff_absmax": float(${params.hic_viz_manual_diff_absmax}),
}
json.dump(out, open("shared_scales.json", "w"), indent=2)
print("[manual] shared scales from config:", out)
PY
  """
}

process HiCTileVizROI {
  publishDir "${params.outdir}/${params.hic_viz_roi_outdir}/${sample_a}_vs_${sample_b}/${roi.name}_${chrom}", mode: 'copy'
  cpus 4
  memory '16 GB'
  time '01:00:00'

  input:
    tuple val(roi), val(sample_a), val(sample_b), val(chrom),
          path(origami_a,  stageAs: 'origami_a'),
          path(prep_a,     stageAs: 'prep_a'),
          path(pred_a,     stageAs: 'pred_a'),
          path(origami_b,  stageAs: 'origami_b'),
          path(prep_b,     stageAs: 'prep_b'),
          path(pred_b,     stageAs: 'pred_b'),
          path(diff_bw),
          path(fp_a,       stageAs: 'fp_a.bw'),
          path(fp_b,       stageAs: 'fp_b.bw'),
          path(fp_diff_bw, stageAs: 'fp_diff.bw'),
          path(peaks_bw_a, stageAs: 'peaks_a.bw'),
          path(peaks_bw_b, stageAs: 'peaks_b.bw'),
          path(shared_scales, stageAs: 'shared_scales.json')

  output:
    path("viz_out"), emit: viz_out

  script:
  def std_flag        = params.hic_viz_standardize_scales ? 'true' : 'false'
  def win             = params.corigami_win as long
  def roi_start       = roi.start_bp as long
  def roi_end         = roi.end_bp as long
  def roi_chrom       = roi.chrom
  def roi_tick        = (roi.tick_mb ?: params.hic_viz_roi_tick_mb) ?: 0.025
  def track_bins_arg  = (params.hic_viz_roi_track_bins ?: 0).toLong() > 0 \
                        ? "--track-bins ${params.hic_viz_roi_track_bins}" : ""
  def sxs_arg         = params.hic_viz_also_side_by_side ? '--also-side-by-side' : ''
  def qn_arg          = params.hic_viz_qn_matrices ? '--qn-matrices' : ''
  def oe_arg          = params.hic_viz_oe ? '--hic-oe' : ''
  def roi_cmap        = params.hic_viz_oe ? params.hic_viz_oe_cmap : params.hic_viz_cmap
  // Gene track under the stacked matrices (side-by-side view). ROI carries the
  // central gene's coordinates + strand; skipped if the ROI has no gene_start.
  def gene_args       = (roi.gene_start && roi.gene_end) ?
    "--gene-name '${roi.gene_name ?: roi.name}' " +
    "--gene-start ${roi.gene_start} " +
    "--gene-end ${roi.gene_end} " +
    "--gene-strand ${roi.strand ?: '+'}" : ''
  """
  set -euo pipefail
  # renderer-rev: 20260803b  (bump to force -resume to re-run this viz after
  # editing HiC_CTCF_ATAC_Viz_v2.py, which Nextflow does not hash by itself)
  module load ${params.moduleLoad}
  mamba activate ${params.deeptools_mamba_environment}

  resolve_bw() {
    local dir="\$1" name="\$2"
    local flat="\${dir}/\${name}"
    [[ -f "\$flat" ]] && echo "\$flat" && return 0
    local stem="\${name%.bw}"
    local deep="\${dir}/\${stem}/\${name}"
    [[ -f "\$deep" ]] && echo "\$deep" && return 0
    local hit
    hit=\$(find "\$dir" -maxdepth 3 -name "\$name" -print -quit 2>/dev/null || true)
    if [[ -n "\$hit" ]]; then echo "\$hit" && return 0; fi
    echo "[error] Could not find \${name} in \${dir}" >&2
    find "\$dir" -maxdepth 3 -name "*.bw" >&2 || true
    return 1
  }

  NPY_A="${origami_a}/${sample_a}/prediction/npy"
  NPY_B="${origami_b}/${sample_b}/prediction/npy"

  ATAC_A=\$(resolve_bw "${prep_a}" "${sample_a}${params.hic_viz_atac_suffix_a}")
  ATAC_B=\$(resolve_bw "${prep_b}" "${sample_b}${params.hic_viz_atac_suffix_b}")

  CTCF_A=\$(resolve_bw "${pred_a}" "${sample_a}${params.hic_viz_ctcf_suffix}")
  CTCF_B=\$(resolve_bw "${pred_b}" "${sample_b}${params.hic_viz_ctcf_suffix}")

  if [[ -n "${params.hic_viz_ctcf_override_b ?: ''}" ]]; then
    CTCF_B="${params.hic_viz_ctcf_override_b}"
  fi

  [[ -d "\$NPY_A" ]] || { echo "[error] missing \$NPY_A"; exit 1; }
  [[ -d "\$NPY_B" ]] || { echo "[error] missing \$NPY_B"; exit 1; }

  # --- resolve the C-Origami tile that actually contains this ROI --------------
  # Tiles are named <chrom>_<start>.npy. Interior tiles are butt-joined (start =
  # multiple of the window), but the terminal tile is anchored to the chromosome
  # END, so its start is NOT a multiple of the window. An ROI in that tail region
  # (e.g. Ccr2 near the end of chr9) has no <chrom>_<multiple>.npy — the old exact
  # filename guess missed it and produced an empty figure. Pick the tile with the
  # largest start that still fully covers [roi_start, roi_end].
  WIN=${win}
  ROI_START=${roi_start}
  ROI_END=${roi_end}
  CHROM=${roi_chrom}

  TILE_START=-1
  TILE_FILE=""
  for f in "\$NPY_A"/\${CHROM}_*.npy; do
    [[ -e "\$f" ]] || continue
    base=\$(basename "\$f")
    s=\${base#\${CHROM}_}; s=\${s%.npy}
    [[ "\$s" =~ ^[0-9]+\$ ]] || continue
    if (( s <= ROI_START )) && (( s + WIN >= ROI_END )) && (( s > TILE_START )); then
      TILE_START=\$s
      TILE_FILE="\$base"
    fi
  done

  if [[ -z "\$TILE_FILE" || "\$TILE_START" -lt 0 ]]; then
    echo "[error] no C-Origami tile in \$NPY_A covers \${CHROM}:\${ROI_START}-\${ROI_END}" >&2
    echo "[error] available \${CHROM} tiles:" >&2
    ls "\$NPY_A"/\${CHROM}_*.npy >&2 || true
    exit 1
  fi

  START_IN_TILE=\$(( ROI_START - TILE_START ))
  END_IN_TILE=\$(( ROI_END - TILE_START ))
  echo "[roi] \${CHROM}:\${ROI_START}-\${ROI_END} -> tile \${TILE_FILE} (tile start \${TILE_START}); within-tile \${START_IN_TILE}-\${END_IN_TILE}"

  FP_ARGS=""
  [[ -s "${fp_a}"       ]] && FP_ARGS+=\" --ctcf-fp-bw ${fp_a}\"
  [[ -s "${fp_b}"       ]] && FP_ARGS+=\" --ctcf-fp-bw-b ${fp_b}\"
  [[ -s "${fp_diff_bw}" ]] && FP_ARGS+=\" --ctcf-fp-diff-bw ${fp_diff_bw}\"

  PEAKS_ARGS=""
  [[ -s "peaks_a.bw" ]] && PEAKS_ARGS+=" --peaks-bw peaks_a.bw"
  [[ -s "peaks_b.bw" ]] && PEAKS_ARGS+=" --peaks-bw-b peaks_b.bw"

  # Cross-loci standardization: pull the one shared scale from the pre-pass and
  # pin the Hi-C color range + side-by-side track/ΔATAC y-axes to it. Off (or a
  # missing/placeholder file) => per-figure auto-scaling.
  SCALE_ARGS=""
  if [[ "${std_flag}" == "true" && -s "shared_scales.json" ]] && grep -q vmax shared_scales.json; then
    read SC_VMIN SC_VMAX SC_AY SC_CY SC_DY < <(python3 -c "import json;d=json.load(open('shared_scales.json'));print(d['vmin'],d['vmax'],d['atac_ymax'],d['ctcf_ymax'],d['diff_absmax'])")
    SCALE_ARGS="--vmin \$SC_VMIN --vmax \$SC_VMAX --fixed-atac-ymax \$SC_AY --fixed-ctcf-ymax \$SC_CY --fixed-diff-ylim \$SC_DY"
    echo "[roi] standardized scales: \$SCALE_ARGS"
  fi

  mkdir -p viz_out

  python3 ${params.hic_viz_script} \\
    --input "\$NPY_A" \\
    --input-b "\$NPY_B" \\
    --pattern "\$TILE_FILE" \\
    --tile-width-bp 2097152 \\
    --start \$START_IN_TILE \\
    --end \$END_IN_TILE \\
    --cmap ${roi_cmap} \\
    --label-a ${sample_a} --label-b ${sample_b} \\
    --ctcf-bw "\$CTCF_A" --atac-bw "\$ATAC_A" \\
    --ctcf-bw-b "\$CTCF_B" --atac-bw-b "\$ATAC_B" \\
    --tick-mb ${roi_tick} \\
    --color-a "${params.hic_viz_color_a}" \\
    --color-b "${params.hic_viz_color_b}" \\
    --atac-diff-bw "${diff_bw}" \\
    \${FP_ARGS} \${PEAKS_ARGS} \\
    ${track_bins_arg} \\
    \${SCALE_ARGS} \\
    --workers ${task.cpus} --colorbar \\
    ${sxs_arg} \\
    ${qn_arg} \\
    ${oe_arg} \\
    ${gene_args} \\
    --output viz_out
  """
}

// -----------------------------------------------------------------------
// Lamina A/B compartment QC (optional). Per-sample, per-tile: calls A/B
// compartments from each predicted Hi-C tile (O/E -> Pearson -> PC1) and
// colors A=warm / B=cool. With an ROI it reports whether the locus sits in
// lamina-B (LAD) territory — a sanity check that the predicted contact
// structure is biologically plausible before trusting it.
// -----------------------------------------------------------------------

process HiCLaminaAB {
  publishDir "${params.outdir}/${params.lamina_ab_outdir}/${sample}/${chrom}", mode: 'copy'
  cpus 2
  memory '16 GB'
  time '01:00:00'

  input:
    tuple val(sample), val(chrom), path(origami_dir, stageAs: 'origami_in')

  output:
    path("lamina_out"), emit: lamina_out

  script:
  def gc_arg  = params.lamina_ab_gc_bw   ? "--gc-bw ${params.lamina_ab_gc_bw}"    : ''
  def lad_arg = params.lamina_ab_lad_bed ? "--lad-bed ${params.lamina_ab_lad_bed}" : ''
  def roi_args = (params.lamina_ab_roi_start && params.lamina_ab_roi_end) ?
    "--roi-start ${params.lamina_ab_roi_start} --roi-end ${params.lamina_ab_roi_end}" : ''
  def win = params.corigami_win ?: 2097152
  """
  set -euo pipefail
  module load ${params.moduleLoad}
  mamba activate ${params.deeptools_mamba_environment}

  # C-Origami writes: origami_<chrom>/<sample>/prediction/npy/<chrom>_<start>.npy
  NPY_DIR="origami_in/${sample}/prediction/npy"
  [[ -d "\$NPY_DIR" ]] || { echo "[error] missing \$NPY_DIR"; exit 1; }

  mkdir -p lamina_out
  python3 ${params.lamina_ab_viz_script} \\
    --input "\$NPY_DIR" \\
    --pattern "${chrom}_*.npy" \\
    --tile-width-bp ${win} \\
    --label "${sample}" \\
    ${gc_arg} ${lad_arg} ${roi_args} \\
    --output-dir lamina_out
  """
}

// -----------------------------------------------------------------------
// SOUNDNESS QC (1): insulation score + CTCF-boundary concordance.
// Per (group, chrom): compute insulation from the predicted tiles, call TAD
// boundaries, and test how often they sit on CTCF peaks vs chance. ROI windows
// on this chromosome are passed through for zoom panels.
// -----------------------------------------------------------------------

process HiCInsulationCTCF {
  publishDir "${params.outdir}/${params.insulation_ctcf_outdir}/${group}/${chrom}", mode: 'copy'
  cpus 2
  memory '16 GB'
  time '01:00:00'

  input:
    tuple val(group), val(chrom),
          path(origami_dir, stageAs: 'origami_in'),
          path(pred_dir,    stageAs: 'pred_in')

  output:
    path("ins_out"), emit: ins_out

  script:
  def win        = params.corigami_win ?: 2097152
  def rois_here  = (params.hic_viz_rois as List).findAll { (it.chrom as String) == (chrom as String) }
  def roi_arg    = rois_here.collect { "${it.name}:${it.start_bp}:${it.end_bp}" }.join(',')
  """
  set -euo pipefail
  module load ${params.moduleLoad}
  mamba activate ${params.deeptools_mamba_environment}

  NPY_DIR="origami_in/${group}/prediction/npy"
  [[ -d "\$NPY_DIR" ]] || { echo "[error] missing \$NPY_DIR"; exit 1; }

  # Locate the CTCF bigWig for this group (flat or nested under the predict dir).
  resolve_bw() {
    local dir="\$1" name="\$2"
    local flat="\${dir}/\${name}"
    [[ -f "\$flat" ]] && echo "\$flat" && return 0
    local hit
    hit=\$(find "\$dir" -maxdepth 3 -name "\$name" -print -quit 2>/dev/null || true)
    [[ -n "\$hit" ]] && echo "\$hit" && return 0
    echo ""
  }
  CTCF_BW=\$(resolve_bw "pred_in" "${group}${params.hic_viz_ctcf_suffix}")
  CTCF_ARG=""
  [[ -n "\$CTCF_BW" && -s "\$CTCF_BW" ]] && CTCF_ARG="--ctcf-bw \$CTCF_BW"

  mkdir -p ins_out
  python3 ${params.insulation_ctcf_script} \\
    --input "\$NPY_DIR" \\
    --chrom "${chrom}" \\
    --tile-width-bp ${win} \\
    --window-bp ${params.insulation_window_bp} \\
    --maxdist-bp ${params.insulation_ctcf_maxdist_bp} \\
    --label "${group}" \\
    --rois "${roi_arg}" \\
    \${CTCF_ARG} \\
    --output-dir ins_out
  """
}

// -----------------------------------------------------------------------
// SOUNDNESS QC (2): contact distance-decay P(s). Per group, aggregate mean
// contact vs genomic separation across every predicted tile (all chroms) and
// plot log-log. CellTypeB is drawn blue, CellTypeA purple (matching the maps).
// -----------------------------------------------------------------------

process HiCDistanceDecay {
  publishDir "${params.outdir}/${params.ps_decay_outdir}/${group}", mode: 'copy'
  cpus 2
  memory '16 GB'
  time '02:00:00'

  input:
    tuple val(group), path(npy_dirs, stageAs: 'origami_*')

  output:
    path("ps_out"), emit: ps_out

  script:
  def win   = params.corigami_win ?: 2097152
  def color = (group as String).contains('Lo') ? params.hic_viz_color_a : params.hic_viz_color_b
  """
  set -euo pipefail
  module load ${params.moduleLoad}
  mamba activate ${params.deeptools_mamba_environment}

  mkdir -p ps_out
  python3 ${params.ps_decay_script} \\
    --input-dir . \\
    --pattern '*.npy' \\
    --tile-width-bp ${win} \\
    --label "${group}" \\
    --color "${color}" \\
    --output-dir ps_out
  """
}

// -----------------------------------------------------------------------
// ATAC browser visualization: manuscript-style stacked ATAC tracks
// Reproduces Bentz et al. 2023 Fig style (4 conditions per cell type)
// -----------------------------------------------------------------------

process ATACBrowserVizPanel {
  publishDir "${params.outdir}/${params.atac_browser_outdir}/${roi.name}", mode: 'copy'
  cpus 2
  memory '8 GB'
  time '00:30:00'

  input:
    tuple val(panel_name),
          val(roi),                              // ROI map: name, chrom, start, end, gene_*, highlight_*, manuscript_*
          val(sample_names),                     // group names, one per panel slot (track)
          val(labels),                           // labels parallel to sample_names
          val(colors),                           // colors parallel to sample_names
          val(track_sizes),                      // replicates per track (parallel to sample_names)
          path(rep_bams, stageAs: 'rep_*.bam')   // flat list of per-replicate filtered BAMs, ordered by (track, replicate)

  output:
    path("${panel_name}_${roi.name}_atac_browser*.png"), emit: png   // auto + optional _manuscript copy

  script:
  // Manuscript ("Genome Tracks") method: per-replicate per-chromosome RPKM, then
  // per-bin mean across the group's replicates (Bentz et al. Fig 2A: "average of
  // 3 replicates in RPKM"). Pass each track's replicate BAMs as a comma-separated
  // list to a single --bam; the viz script normalizes per replicate and averages.
  def n_tracks = sample_names.size()
  def offsets = []
  int acc = 0
  track_sizes.each { s -> offsets << acc; acc += (s as int) }
  def bam_args = (0..<n_tracks).collect { i ->
    int s0 = offsets[i]
    int k  = track_sizes[i] as int
    def reps = (0..<k).collect { j -> rep_bams[s0 + j].name }.join(',')
    "--bam '${reps}' --label '${labels[i]}' --color '${colors[i]}'"
  }.join(" \\\n    ")

  def highlight_args = (roi.highlight_start && roi.highlight_end) ?
    "--highlight-start ${roi.highlight_start} --highlight-end ${roi.highlight_end}" : ""

  def gene_args = roi.gene_name ?
    "--gene-name '${roi.gene_name}' " +
    "--gene-start ${roi.gene_start} " +
    "--gene-end ${roi.gene_end} " +
    "--gene-strand ${roi.gene_strand ?: '+'}" : ""

  def frag_flag = params.atac_browser_count_fragments ? '--count-fragments' : ''

  // Manuscript-matched copy is only emitted when the ROI explicitly sets a
  // manuscript_ymax (only Abcc2 needs to match the published 271 ceiling).
  // For the other ROIs the auto-scaled figure alone is what we want.
  def manuscript_args
  if (roi.manuscript_ymax) {
    def man_start = roi.manuscript_start ?: roi.start
    def man_end   = roi.manuscript_end   ?: roi.end
    def yticks_arg = roi.manuscript_yticks_values ?
      "--manuscript-yticks-values '${roi.manuscript_yticks_values}'" : ''
    manuscript_args = "--manuscript-start ${man_start} --manuscript-end ${man_end} " +
                      "--manuscript-ymax ${roi.manuscript_ymax} ${yticks_arg}"
  } else {
    manuscript_args = "--no-manuscript-copy"
  }
  """
  set -euo pipefail
  mamba activate ${params.deeptools_mamba_environment}

  python3 ${params.atac_browser_viz_script} \\
    ${bam_args} \\
    --chrom ${roi.chrom} \\
    --start ${roi.start} \\
    --end   ${roi.end} \\
    --min-mapq ${params.atac_browser_min_mapq ?: 0} ${frag_flag} \\
    ${highlight_args} \\
    ${gene_args} \\
    --bins ${params.atac_browser_bins ?: 500} \\
    ${manuscript_args} \\
    --output '${panel_name}_${roi.name}_atac_browser.png'
  """
}

// -----------------------------------------------------------------------
// HOMER ATAC-seq peak analysis branch
// Reproduces: Bentz et al. 2023 (biorxiv 2023.11.17.567601)
// makeTagDirectory → findPeaks (per replicate) → mergePeaks (global) →
// featureCounts → FPKM → quantile normalization → ≥2-replicate filter →
// annotatePeaks
// -----------------------------------------------------------------------

process HOMERMakeTagDir {
  publishDir "${params.outdir}/${sample}/homer_atac", mode: 'copy'
  cpus 4
  memory '16 GB'
  time '04:00:00'

  input:
    tuple val(sample), path(bam)

  output:
    tuple val(sample), path("tagdir_${sample}"), emit: tag_dir_ch

  script:
  """
  set -euo pipefail
  module load ${params.moduleLoad} ${params.homer_module}

  samtools index -@ ${task.cpus} "${bam}"
  makeTagDirectory "tagdir_${sample}" "${bam}" \
    -genome ${params.homer_genome} \
    -format sam \
    -checkGC
  """
}

process HOMERFindPeaks {
  publishDir "${params.outdir}/${sample}/homer_atac", mode: 'copy'
  cpus 2
  memory '16 GB'
  time '02:00:00'

  input:
    tuple val(sample), path(tag_dir)

  output:
    tuple val(sample), path("${sample}_peaks.txt"), emit: peaks_ch

  script:
  """
  set -euo pipefail
  module load ${params.moduleLoad} ${params.homer_module}

  findPeaks "${tag_dir}" \
    ${params.homer_findpeaks_opts} \
    -o "${sample}_peaks.txt"
  """
}

process HOMERMergePeaks {
  publishDir "${params.outdir}/${params.homer_atac_outdir}", mode: 'copy'
  cpus 2
  memory '16 GB'
  time '02:00:00'

  input:
    path(peak_files)

  output:
    path("merged_peaks.txt"), emit: merged_peaks_txt_ch
    path("merged_peaks.saf"), emit: merged_peaks_saf_ch

  script:
  """
  set -euo pipefail
  module load ${params.moduleLoad} ${params.homer_module}

  mergePeaks ${peak_files.join(' ')} > merged_peaks.txt

  # Convert HOMER peak format to featureCounts SAF (1-based, same as HOMER)
  printf "GeneID\\tChr\\tStart\\tEnd\\tStrand\\n" > merged_peaks.saf
  awk 'BEGIN{OFS="\\t"} !/^#/ && NF>=5 {print \$1, \$2, \$3, \$4, \$5}' \
    merged_peaks.txt >> merged_peaks.saf
  """
}

process FeatureCountsPeaks {
  publishDir "${params.outdir}/${params.homer_atac_outdir}", mode: 'copy'
  cpus 8
  memory '16 GB'
  time '04:00:00'

  input:
    path(saf)
    path(bams)

  output:
    path("peak_counts.txt"),          emit: counts_ch
    path("peak_counts.txt.summary"),  emit: counts_summary_ch

  script:
  // Manuscript FPKM = "Fragment Reads Per Kb Million" — count fragments, not reads.
  // In subread >= 2.0.2 `-p` only declares paired-end input; `--countReadPairs`
  // is required to actually count fragments (otherwise mates are counted twice,
  // ~2x inflation). `--countReadPairs` is a no-op/error on older subread, so drop
  // it if your module predates 2.0.2.
  def pe_flag = params.featurecounts_paired ? '-p --countReadPairs' : ''
  """
  set -euo pipefail
  module load ${params.moduleLoad} subread

  featureCounts \
    -F SAF \
    -a "${saf}" \
    -o peak_counts.txt \
    -T ${task.cpus} \
    ${pe_flag} \
    ${bams.join(' ')}
  """
}

process QuantileNormFilter {
  publishDir "${params.outdir}/${params.homer_atac_outdir}", mode: 'copy'
  cpus 2
  memory '16 GB'
  time '02:00:00'

  input:
    path(counts)
    path(groupfile)

  output:
    path("atac_fpkm.txt"),           emit: fpkm_ch
    path("atac_quantile_norm.txt"),  emit: quantile_norm_ch
    path("atac_filtered_peaks.txt"), emit: filtered_peaks_ch

  script:
  """
  set -euo pipefail
  module load ${params.moduleLoad} ${params.r_module}
  Rscript - <<'REOF'
  ct_raw <- read.table("${counts}", header=TRUE, sep="\\t",
                        comment.char="#", check.names=FALSE)
  meta   <- ct_raw[, c("Geneid","Chr","Start","End","Strand","Length")]
  counts <- as.matrix(ct_raw[, 7:ncol(ct_raw)])
  rownames(counts) <- meta\$Geneid

  # Strip path/extension from BAM column names to match groupfile Sample names
  colnames(counts) <- sub("\\\\.filtered\$", "", sub(".*[/\\\\]", "", sub("\\\\.bam\$", "", colnames(counts))))

  # --- FPKM ---
  peak_len_kb <- meta\$Length / 1000
  lib_M       <- colSums(counts) / 1e6
  fpkm        <- sweep(counts, 1, peak_len_kb, "/")
  fpkm        <- sweep(fpkm, 2, lib_M, "/")
  write.table(cbind(meta, as.data.frame(fpkm)), "atac_fpkm.txt",
              sep="\\t", quote=FALSE, row.names=FALSE)

  # --- Quantile normalization (manuscript method) ---
  # 1) rank each column  2) sort each column  3) row means  4) substitute means at ranks
  ranks   <- apply(fpkm, 2, rank, ties.method="average")
  sorted  <- apply(fpkm, 2, sort)
  rm_vals <- rowMeans(sorted)
  qn      <- apply(ranks, 2, function(r) rm_vals[round(r)])
  rownames(qn) <- rownames(fpkm)
  write.table(cbind(meta, as.data.frame(qn)), "atac_quantile_norm.txt",
              sep="\\t", quote=FALSE, row.names=FALSE)

  # --- Filter: peaks in >= 2 replicates of any group ---
  grp_df <- read.csv("${groupfile}", stringsAsFactors=FALSE)
  grp_df\$Sample <- sub("\\\\.bam\$", "", grp_df\$Sample)
  groups <- unique(grp_df\$Group)

  keep <- rowSums(sapply(groups, function(g) {
    samps <- grp_df\$Sample[grp_df\$Group == g]
    samps <- samps[samps %in% colnames(counts)]
    if (length(samps) < 2) return(rep(FALSE, nrow(counts)))
    rowSums(counts[, samps, drop=FALSE] > 0) >= 2
  })) > 0

  write.table(cbind(meta[keep, ], as.data.frame(qn[keep, , drop=FALSE])),
              "atac_filtered_peaks.txt", sep="\\t", quote=FALSE, row.names=FALSE)

  cat(sprintf("[QuantileNormFilter] total peaks: %d | after >=2-replicate filter: %d\\n",
              nrow(fpkm), sum(keep)))
  REOF
  """
}

process HOMERAnnotatePeaks {
  publishDir "${params.outdir}/${params.homer_atac_outdir}", mode: 'copy'
  cpus 4
  memory '16 GB'
  time '02:00:00'

  input:
    path(merged_peaks)

  output:
    path("merged_peaks_annotated.txt"), emit: annotated_peaks_ch

  script:
  """
  set -euo pipefail
  module load ${params.moduleLoad} ${params.homer_module}

  annotatePeaks.pl "${merged_peaks}" ${params.homer_genome} \
    > merged_peaks_annotated.txt
  """
}

process PeaksBigWig {
  publishDir "${params.outdir}/${params.homer_atac_outdir}/peaks_bw", mode: 'copy'
  cpus 2
  memory '16 GB'
  time '01:00:00'

  input:
    path(filtered_peaks)
    path(groupfile)

  output:
    path("*.peaks_qn.bw"), emit: peaks_bw_ch

  script:
  """
  set -euo pipefail
  mamba activate ${params.deeptools_mamba_environment}
  module load ${params.moduleLoad}

  python3 - <<'PY'
import sys, csv
from collections import defaultdict
import pyBigWig

chrom_sizes = {}
with open("${params.corigami_chrom_sizes}") as f:
    for line in f:
        parts = line.strip().split()
        if len(parts) >= 2:
            chrom_sizes[parts[0]] = int(parts[1])

groups = defaultdict(list)
with open("${groupfile}") as f:
    reader = csv.DictReader(f)
    for row in reader:
        sample = row["Sample"].replace(".bam", "")
        groups[row["Group"]].append(sample)

with open("${filtered_peaks}") as f:
    reader = csv.DictReader(f, delimiter="\\t")
    fieldnames = reader.fieldnames or []
    rows = list(reader)

for grp, samps in groups.items():
    present = [s for s in samps if s in fieldnames]
    if not present:
        print(f"[PeaksBigWig] no columns for group {grp}, skipping", file=sys.stderr)
        continue

    by_chrom = defaultdict(list)
    for row in rows:
        ch = row["Chr"]
        if ch not in chrom_sizes:
            continue
        s, e = int(row["Start"]), int(row["End"])
        if s >= e or e > chrom_sizes[ch]:
            continue
        vals = [float(row[c]) for c in present if row.get(c) not in ("", "NA", None)]
        if not vals:
            continue
        mean_qn = max(0.0, sum(vals) / len(vals))
        by_chrom[ch].append((s, e, mean_qn))

    outname = f"{grp}.peaks_qn.bw"
    bw = pyBigWig.open(outname, "w")
    bw.addHeader(sorted(chrom_sizes.items()))
    for ch in sorted(by_chrom.keys()):
        entries = sorted(by_chrom[ch])
        bw.addEntries([ch]*len(entries), [r[0] for r in entries],
                      ends=[r[1] for r in entries], values=[r[2] for r in entries])
    bw.close()
    print(f"[PeaksBigWig] wrote {outname} ({sum(len(v) for v in by_chrom.values())} peaks)")
PY
  """
}

// -----------------------------------------------------------------------
// HOMER peak barplots — "Mean normalized ATAC signal for highlighted
// regions" (Bentz et al. 2023, Figure 2A, right-hand panels).
//
// Pure consumer of the HOMER quantile-normalized peak table
// (atac_filtered_peaks.txt from QuantileNormFilter). Completely independent
// of maxATAC / C-Origami — this is the HOMER side of Fig 2A that pairs with
// the genome tracks from ATACBrowserVizPanel. One figure per (panel x ROI),
// bars ordered/colored/labeled to match that panel's track figure.
// -----------------------------------------------------------------------
process ATACPeakBarplot {
  publishDir "${params.outdir}/${params.atac_peak_barplot_outdir}/${roi.name}", mode: 'copy'
  cpus 1
  memory '4 GB'
  time '00:20:00'

  input:
    tuple val(panel_name),
          val(roi),                 // ROI map: name, chrom, highlight_start, highlight_end, ...
          val(group_names),         // panel groups in display order
          val(labels),              // labels parallel to group_names
          val(colors),              // colors parallel to group_names
          path(filtered_peaks),     // atac_filtered_peaks.txt (quantile-norm, >=2-rep)
          path(groupfile)           // Sample,Group CSV

  output:
    path("${panel_name}_${roi.name}_peak_barplot.png"), emit: png
    path("${panel_name}_${roi.name}_peak_barplot.csv"), emit: csv

  script:
  def n = group_names.size()
  def group_args = (0..<n).collect { i ->
    "--group '${group_names[i]}' --label '${labels[i]}' --color '${colors[i]}'"
  }.join(" \\\n    ")
  // Highlighted window = the gray box on the genome track; fall back to the
  // full ROI if a highlight was not defined for this region.
  def hstart = (roi.highlight_start ?: roi.start) as long
  def hend   = (roi.highlight_end   ?: roi.end)   as long
  def mp     = params.atac_peak_barplot_multipeak ?: 'mean'
  """
  set -euo pipefail
  mamba activate ${params.deeptools_mamba_environment}

  python3 ${params.atac_peak_barplot_script} \\
    --peaks "${filtered_peaks}" \\
    --groupfile "${groupfile}" \\
    --chrom ${roi.chrom} \\
    --highlight-start ${hstart} \\
    --highlight-end ${hend} \\
    --region-name '${roi.name}' \\
    --multi-peak ${mp} \\
    ${group_args} \\
    --output '${panel_name}_${roi.name}_peak_barplot.png'
  """
}

// -----------------------------
// Workflow (single unnamed entrypoint)
// -----------------------------
workflow {
  // Inputs -> (sample, bam)
  def raw_bams = Channel.fromPath(params.input_pattern, checkIfExists: true)
  def bam_only = raw_bams.filter { it.name.endsWith('.bam') && !it.name.endsWith('.bam.bai') }
  def bam_ch   = bam_only.map { bam -> tuple(bam.baseName.replaceAll(/_chr$/, ''), bam) }

  // 1) chr-append
  BamChrAppend(bam_ch)
  def prepped_bam_ch = BamChrAppend.out.prepped_bam_ch

  // 1b) per-replicate filter: remove duplicates, chrM, low-MAPQ, blacklist
  ATACFilterBam(prepped_bam_ch)
  def filtered_bam_ch = ATACFilterBam.out.filtered_bam_ch

  // ---- HOMER ATAC peak analysis branch (runs on per-replicate BAMs) ----
  // Reproduces manuscript: makeTagDir → findPeaks → mergePeaks → featureCounts
  //                        → FPKM → quantile norm → ≥2 replicate filter → annotate
  // PeaksBigWig emits per-group QN signal tracks for the HiC tile visualizer.
  def peaks_bw_per_group_ch = Channel.empty()
  if (params.run_homer_atac) {
    HOMERMakeTagDir(filtered_bam_ch)
    HOMERFindPeaks(HOMERMakeTagDir.out.tag_dir_ch)

    def all_peaks_ch = HOMERFindPeaks.out.peaks_ch
      .map { sample, peaks -> peaks }
      .collect()
    HOMERMergePeaks(all_peaks_ch)

    def all_bams_ch = filtered_bam_ch
      .map { sample, bam -> bam }
      .collect()
    FeatureCountsPeaks(HOMERMergePeaks.out.merged_peaks_saf_ch, all_bams_ch)

    QuantileNormFilter(
      FeatureCountsPeaks.out.counts_ch,
      file(params.groupfile)
    )

    HOMERAnnotatePeaks(HOMERMergePeaks.out.merged_peaks_txt_ch)

    PeaksBigWig(
      QuantileNormFilter.out.filtered_peaks_ch,
      file(params.groupfile)
    )
    // flatten glob output → (group, peaks.bw) tuples for joining into viz
    peaks_bw_per_group_ch = PeaksBigWig.out.peaks_bw_ch
      .flatten()
      .map { bw -> tuple(bw.name.replaceAll(/\.peaks_qn\.bw$/, ''), bw) }

    // ---- HOMER peak barplots: "mean normalized ATAC signal" (Fig 2A right) ----
    // One figure per (panel × ROI), reusing the genome-track panel/ROI defs so
    // each barplot pairs 1:1 with its ATACBrowserVizPanel track figure.
    if (params.run_atac_peak_barplot) {
      def barplot_panel_ch = Channel
        .fromList(params.atac_browser_panels as List)
        .map { panel -> tuple(panel.name as String,
                              panel.samples as List,
                              panel.labels  as List,
                              panel.colors  as List) }

      def barplot_roi_ch = Channel.fromList(params.atac_browser_rois as List)

      def barplot_in_ch = barplot_panel_ch
        .combine(barplot_roi_ch)                              // (panel_name, groups, labels, colors, roi)
        .map { panel_name, groups, labels, colors, roi ->
          tuple(panel_name, roi, groups, labels, colors)
        }
        .combine(QuantileNormFilter.out.filtered_peaks_ch)   // append filtered peaks (single value, broadcast)
        .combine(Channel.fromPath(params.groupfile))         // append groupfile (single value, broadcast)

      ATACPeakBarplot(barplot_in_ch)
    }
  }

  // --- read groupfile: Sample is filename like CellTypeA_GroupB_Control1.chr.bam
  def group_map_ch = Channel
    .fromPath(params.groupfile)
    .splitCsv(header:true)
    .map { row ->
      def s = row.Sample.toString().replaceAll(/\.bam$/, '')
      tuple(s, row.Group.toString())
    }

  // attach group to each filtered BAM, KEEPING the sample id so we can
  // downsample per-sample (see below) before merging.
  def sample_bam_group_ch = filtered_bam_ch
    .join(group_map_ch, by: 0)                       // (sample, bam, group)

  // (group, bam) — RAW per-replicate filtered BAMs, grouped for the merge and
  // reused UNCHANGED by the manuscript ATAC-browser viz (per-chrom RPKM). These
  // must stay un-downsampled so that figure keeps reproducing the manuscript.
  def bam_with_group = sample_bam_group_ch
    .map { sample, bam, group -> tuple(group, bam) } // (group, bam)
  def grouped_bams = bam_with_group.groupTuple()     // (group, [raw filtered bams])

  // ---- (1) PER-SAMPLE downsampling — feeds maxATAC / C-Origami only ----------
  // The C-Origami/maxATAC authors recommend equalizing EACH sample's ATAC depth
  // BEFORE maxATAC to remove sequencing-depth bias between samples (group-level
  // total equalization alone left a systematic CellTypeB>high offset). Target =
  // params.downsample_target_reads (fixed absolute, e.g. 10M usable reads).
  // Samples with fewer usable reads pass through unchanged (no upsampling).
  def bams_for_merge_ch
  if (!params.run_downsample) {
    log.info "[ds] run_downsample = false — merging RAW filtered BAMs (no downsampling)"
    bams_for_merge_ch = grouped_bams
  } else {
    def per_sample_target = params.downsample_target_reads as long
    log.info "[ds] per-sample downsample target = ${per_sample_target} usable reads " +
             "(samples below this pass through unchanged)"

    // count usable reads per SAMPLE
    CountUsableReadsSample(sample_bam_group_ch.map { s, bam, g -> tuple(s, bam) })
    def sample_reads_ch = CountUsableReadsSample.out.sample_reads_ch    // (sample, bam, reads)

    def ds_sample_in_ch = sample_reads_ch
      .map { s, bam, n -> tuple(s, bam, (n.toString().trim() as long), per_sample_target) }

    DownsampleSampleBam(ds_sample_in_ch)               // (sample, sample_ds.bam)
    // re-attach group, then group the downsampled BAMs for the merge
    bams_for_merge_ch = DownsampleSampleBam.out.sample_ds_bam_ch
      .join(group_map_ch, by: 0)                       // (sample, ds_bam, group)
      .map { s, bam, g -> tuple(g, bam) }              // (group, ds_bam)
      .groupTuple()                                    // (group, [ds bams])
  }

  // merge (downsampled, or raw when run_downsample=false) replicates per group
  MergeGroupBams(bams_for_merge_ch)
  def merged_group_bam_ch = MergeGroupBams.out.merged_group_bam_ch  // (group, group.merged.bam)

  // count usable reads per MERGED group bam
  CountUsableReads(merged_group_bam_ch)
  def group_reads_ch = CountUsableReads.out.group_reads_ch          // (group, bam, reads)

  // ---- (2) GROUP-total equalization — optional 2nd stage ---------------------
  // maxATAC prepares the MERGED per-condition BAM, so even after per-sample
  // downsampling the two conditions can differ in merged depth (unequal
  // replicate counts / passthroughs — e.g. a half-depth rep kept as passthrough).
  // Trim the larger merged group to the smaller so maxATAC sees identical depth
  // per condition. Auto target = min merged reads across groups (manual override
  // via params.group_downsample_reads still honored). Disable with
  // run_group_equalize = false to use per-sample downsampling alone.
  def group_ds_bam_ch
  if (params.run_downsample && params.run_group_equalize) {
    def min_group_reads_ch = group_reads_ch
      .map { g, bam, n -> n as long }
      .reduce { a, b -> Math.min(a as long, b as long) }

    def target_reads_ch = min_group_reads_ch.map { minN ->
      def manual = params.group_downsample_reads as long
      def tgt = manual > 0 ? manual : minN
      log.info "[group-eq] min merged usable reads across groups = ${minN}; target = ${tgt} " +
               "(mode=${manual > 0 ? 'manual' : 'auto-min'})"
      return tgt
    }

    def ds_in_ch = group_reads_ch
      .map { g, bam, n ->
        tuple(g, bam, (n.toString().trim() as long))
      }
      .combine(target_reads_ch)
      .map { g, bam, n_reads, tgt ->
        tuple(g, bam, (n_reads as long), (tgt as long))
      }

    DownsampleGroupBam(ds_in_ch)
    group_ds_bam_ch = DownsampleGroupBam.out.group_ds_bam_ch        // (group, group.group_ds.bam)
  } else {
    if (params.run_downsample)
      log.info "[group-eq] run_group_equalize = false — feeding per-sample-downsampled merges straight to maxATAC"
    group_ds_bam_ch = merged_group_bam_ch
  }

  // 2) maxATAC prepare
  MaxATACPrepare(group_ds_bam_ch)
  def prep_ch = MaxATACPrepare.out.prep_ch

  // ---- ATAC browser viz: manuscript-style stacked ATAC tracks (Abcc2 locus) ----
  // Validates ATAC signal against Bentz et al. 2023 Figure.
  // Runs immediately after maxATAC prepare — does NOT require HiC prediction.
  if (params.run_atac_browser_viz) {

    // Expand each panel definition into (sample, panel_name, idx, label, color) rows
    def panel_samples_ch = Channel
      .fromList(params.atac_browser_panels as List)
      .flatMap { panel ->
        panel.samples.withIndex().collect { s, idx ->
          tuple(s as String, panel.name as String, idx as int,
                panel.labels[idx] as String, panel.colors[idx] as String)
        }
      }

    // Manuscript ("Genome Tracks") method: feed the per-replicate, filtered BAMs
    // (pre-merge, pre-downsample) so each replicate gets its own per-chromosome
    // RPKM normalization, and the viz script means them per bin. `grouped_bams`
    // is (group, [filtered_bam_rep1, filtered_bam_rep2, ...]) — exactly the
    // replicate list the manuscript averages over.
    def panel_bundle_ch = panel_samples_ch
      .join(grouped_bams, by: 0)
      .map { group, panel_name, idx, label, color, bams ->
        tuple(panel_name, idx, group, label, color, bams)
      }
      .groupTuple(by: 0)
      .map { panel_name, indices, groups, labels, colors, bam_lists ->
        // Sort parallel lists by idx so track order matches the panel definition
        def order = indices.withIndex()
                           .sort { a, b -> a[0] <=> b[0] }
                           .collect { it[1] }
        def sorted_groups = order.collect { groups[it]    }
        def sorted_labels = order.collect { labels[it]    }
        def sorted_colors = order.collect { colors[it]    }
        def sorted_bams   = order.collect { bam_lists[it] }   // List<List<Path>>
        def track_sizes   = sorted_bams.collect { it.size() }
        def rep_bams_flat = sorted_bams.flatten()
        tuple(panel_name, sorted_groups, sorted_labels, sorted_colors,
              track_sizes, rep_bams_flat)
      }

    // Cross every panel with every ROI so each (panel × ROI) pair runs once.
    def roi_ch = Channel.fromList(params.atac_browser_rois as List)

    panel_bundle_ch
      .combine(roi_ch)
      .map { panel_name, sample_names, labels, colors, track_sizes, rep_bams, roi ->
        tuple(panel_name, roi, sample_names, labels, colors, track_sizes, rep_bams)
      }
      .set { atac_browser_input_ch }

    ATACBrowserVizPanel(atac_browser_input_ch)
  }

  // TOBIAS: bias-correct and score footprints (runs in parallel with maxATAC)
  def fp_score_ch = Channel.empty()
  if (params.run_tobias) {
    TOBIASCorrect(group_ds_bam_ch)
    TOBIASScore(TOBIASCorrect.out.corrected_bw_ch)
    fp_score_ch = TOBIASScore.out.fp_score_ch   // (group, footprint_score.bw)
  }

  // 3) per-chrom maxATAC predict
  def chroms_list = (params.chroms as String).split(',').collect { it.trim() }.findAll { it }
  MaxATACPredictChrom(prep_ch, chroms_list)
  def pred_ch = MaxATACPredictChrom.out.pred_ch

  // Debug: peek at what the channel carries
  pred_ch.view { s, c, prep, pdir -> "pred_ch: s=${s} c=${c} prep=${prep} pred=${pdir}" }

  // 4) optional benchmark
  if (params.run_benchmark) {
    def pred_by_sample = pred_ch
        .map { s, c, prep, dir -> tuple(s, prep, dir) }  // (s, prep, pred)
        .groupTuple()                                     // (s, [prep...], [pred...])
        .map { s, preps, preds ->
            // sanity: all prep paths for a sample should be the same
            def uniq = preps.unique()
            if( uniq.size() != 1 ) {
              log.warn "Multiple prep dirs for sample ${s}; using first: ${uniq}"
            }
            tuple(s, uniq[0], preds)                      // (s, prep_dir, [predict_dirs])
        }
  
    // Optional: peek once to verify
    // pred_by_sample.take(5).view { s, prep, preds -> "bench_in: ${s}\n  prep=${prep}\n  n_preds=${preds.size()}" }
  
    MaxATACBenchmark(pred_by_sample)
  } 

  // 5) C-Origami per chrom (group-level, merge+downsample path).
  //    Kept running as a reference artifact; downstream heatmap viz now uses
  //    the per-replicate-averaged tiles built below (5a) instead of origami_ch.
  COrigamiPredictChrom(pred_ch)
  def origami_ch = COrigamiPredictChrom.out.origami_ch

  // 5a) Manuscript-faithful Hi-C path: run the full per-rep chain, then
  //     element-wise average the predicted contact matrices across each
  //     group's replicates. maxATAC normalizes each replicate to RP20M
  //     internally, so every replicate enters the average with equal weight
  //     — no merge, no downsample, no flattening of between-group contrast.
  MaxATACPrepareReplicate(filtered_bam_ch)
  def prep_rep_ch = MaxATACPrepareReplicate.out.prep_ch

  MaxATACPredictChromReplicate(prep_rep_ch, chroms_list)
  def pred_rep_ch = MaxATACPredictChromReplicate.out.pred_ch

  COrigamiPredictChromReplicate(pred_rep_ch)
  def origami_rep_ch = COrigamiPredictChromReplicate.out.origami_ch

  // groupTuple keeps samples_list and dirs_list in parallel order so the
  // averager can pair each staged rep_*/ with its originating sample name.
  // NOTE: use combine(by:0), NOT join. origami_rep_ch emits (sample, chrom, dir)
  // with each sample repeated once per chromosome (19x); group_map_ch emits each
  // sample once. join treats keys as unique and pairs duplicates 1:1, silently
  // dropping 18/19 chrom-items per sample — collapsing each 4-replicate WT group
  // into single-replicate (group, chrom) tasks. combine(by:0) emits the full
  // cross product for the matching key, tagging every chrom-item with its group.
  def origami_avg_in_ch = origami_rep_ch
    .combine(group_map_ch, by: 0)                                   // (sample, chrom, dir, group)
    .map { sample, chrom, dir, group -> tuple(group, chrom, sample, dir) }
    .groupTuple(by: [0, 1])                                          // (group, chrom, [samples], [dirs])

  COrigamiTilesGroupAvg(origami_avg_in_ch)
  def origami_avg_ch = COrigamiTilesGroupAvg.out.origami_avg_ch       // (group, chrom, origami_<chrom>_avg)

  // 5b) Lamina A/B compartment QC — consume the per-rep-averaged tiles.
  if (params.run_lamina_ab) {
    def lamina_chrom = (params.lamina_ab_chrom ?: params.hic_viz_roi_chrom) as String
    def lamina_in = origami_avg_ch.filter { g, c, o -> c == lamina_chrom }
    HiCLaminaAB(lamina_in)
  }

  // ── Biological-soundness QC: insulation/CTCF concordance + P(s) decay ──
  if (params.run_insulation_ctcf) {
    def qc_viz_chroms = (params.hic_viz_chrom as String).split(',').collect { it.trim() } as Set
    // (group, chrom, origami_dir) ⋈ (group, chrom, prep_dir, pred_dir) → keep ROI chroms
    def ins_in = origami_avg_ch
      .join(pred_ch, by: [0, 1])
      .filter { g, c, orig, prep, pred -> qc_viz_chroms.contains(c as String) }
      .map    { g, c, orig, prep, pred -> tuple(g, c, orig, pred) }
    HiCInsulationCTCF(ins_in)
  }

  if (params.run_ps_decay) {
    // Aggregate P(s) across ALL predicted chromosomes per group.
    def ps_in = origami_avg_ch
      .map { g, c, orig -> tuple(g, orig) }
      .groupTuple()
    HiCDistanceDecay(ps_in)
  }

  if (params.run_hic_tile_viz) {

    // pred_ch emits:        (group, chrom, prep_dir, pred_dir)        — side-track bigWigs (group merge path)
    // origami_avg_ch emits: (group, chrom, origami_dir_averaged)      — heatmap source (per-rep average)

    // join => (group, chrom, prep_dir, pred_dir, origami_avg_dir)
    def bundle = pred_ch
      .join(origami_avg_ch, by: [0,1])
      .map { s, chrom, prep, pred, orig ->
        tuple(s, chrom, orig, prep, pred)     // (group, chrom, orig, prep, pred)
      }

    bundle
      .filter { s, c, o, p, pr -> c == (params.hic_viz_chrom as String) }
      .view   { s, c, o, p, pr -> "bundle: s=$s c=$c orig=$o prep=$p pred=$pr" } 

    // pairs_ch emits: (pair_id, a, b)
    def pairs_ch = Channel
      .fromList(params.hic_viz_pairs as List)
      .map { p ->
        def toks = p.toString().split(':')
        def a = toks[0]
        def b = toks[1]
        tuple("${a}_vs_${b}", a, b)
      }
 
    pairs_ch.view { pid, a, b -> "pair: $pid  A=$a  B=$b" }

    // BigwigCompare: build one (prep_a, prep_b) tuple per comparison pair
    // then compute log2(A/B) ATAC ratio bigWig genome-wide
    def bwc_a_ch = prep_ch
      .join(pairs_ch.map { pid, a, b -> tuple(a, b) }, by: 0)   // (a, prep_a, b)
      .map { a, prep_a, b -> tuple(a, b, prep_a) }
    def bwc_b_ch = prep_ch
      .join(pairs_ch.map { pid, a, b -> tuple(b, a) }, by: 0)   // (b, prep_b, a)
      .map { b, prep_b, a -> tuple(a, b, prep_b) }
    def pair_preps_ch = bwc_a_ch
      .join(bwc_b_ch, by: [0, 1])
      .map { a, b, prep_a, prep_b -> tuple(a, b, prep_a, prep_b) }
    BigwigCompare(pair_preps_ch)
    def diff_bw_ch = BigwigCompare.out.diff_bw_ch   // (sample_a, sample_b, diff_bw)

    // Key pairs by sample_a
    def a_keyed = pairs_ch.map { pid, a, b -> tuple(a, pid, a, b) }  // key = a
  
    // join bundle with a_keyed by sample => flattened tuple:
    // (sample, chrom, orig, prep, pred, pid, a, b)
    // combine(by:0), NOT join: bundle repeats each group key once per chrom (19x)
    // while a_keyed has it once per pair, so join would collapse to a single chrom
    // and compare_in (joined on (pair,chrom)) would come up empty — no heatmaps.
    def A_side = bundle
      .combine(a_keyed, by: 0)
      .map { s, chrom, orig, prep, pred, pid, a, b ->
        tuple(pid, a, b, chrom, orig, prep, pred)
      }
  
    // Key pairs by sample_b
    def b_keyed = pairs_ch.map { pid, a, b -> tuple(b, pid, a, b) }  // key = b
  
    def B_side = bundle
      .combine(b_keyed, by: 0)                                  // combine(by:0), not join — see A_side
      .map { s, chrom, orig, prep, pred, pid, a, b ->
        tuple(pid, a, b, chrom, orig, prep, pred)
      }
  
    // Join A & B by (pair_id, chrom)
    // output flattened:
    // (pid, a, b, chrom, origA, prepA, predA, origB, prepB, predB)
    def compare_in = A_side
      .join(B_side, by: [0,3])
      .map { pid, chrom, a, b, origA, prepA, predA, a2, b2, origB, prepB, predB ->
    
        // optional sanity check
        if( a != a2 || b != b2 ) {
          log.warn "Pair mismatch for ${pid} ${chrom}: A_side=${a}:${b} B_side=${a2}:${b2}"
        }
    
        tuple(a, b, chrom, origA, prepA, predA, origB, prepB, predB)
      }
  
    // Filter to the chromosomes listed in hic_viz_chrom (comma-separated)
    if (params.hic_viz_chrom) {
      def viz_chroms = (params.hic_viz_chrom as String).split(',').collect { it.trim() } as Set
      compare_in = compare_in.filter { a, b, c, oa, pa, pra, ob, pb, prb -> viz_chroms.contains(c) }
    }

    // Attach the per-pair ATAC diff bigWig to every (a, b, chrom) row.
    // combine(by:[0,1]) broadcasts the single-per-pair entry to all matching chrom rows.
    def compare_with_diff = compare_in
      .combine(diff_bw_ch, by: [0, 1])
      // (a, b, chrom, origA, prepA, predA, origB, prepB, predB, diff_bw)  — 10 elements

    // Extend with TOBIAS footprint paths (real files or /dev/null placeholder)
    def fp_none = file('/dev/null')
    def compare_final

    if (params.run_tobias) {
      // Build (a, b, fp_a, fp_b) pair channel from per-group footprint scores
      def fp_pair_a = fp_score_ch
        .join(pairs_ch.map { pid, a, b -> tuple(a, b) }, by: 0)
        .map { a, fp_a, b -> tuple(a, b, fp_a) }
      def fp_pair_b = fp_score_ch
        .join(pairs_ch.map { pid, a, b -> tuple(b, a) }, by: 0)
        .map { b, fp_b, a -> tuple(a, b, fp_b) }
      def fp_pairs_ch = fp_pair_a
        .join(fp_pair_b, by: [0, 1])
        .map { a, b, fp_a, fp_b -> tuple(a, b, fp_a, fp_b) }

      // BINDetect: score CTCF motif instances in both conditions → CTCF-specific binding bigWigs
      TOBIASBINDetect(fp_pairs_ch)
      def bindetect_bw_ch = TOBIASBINDetect.out.bindetect_bw_ch  // (a, b, ctcf_fp_a, ctcf_fp_b)

      // Log2 ratio of CTCF binding scores across conditions
      FootprintCompare(bindetect_bw_ch)
      def diff_fp_ch = FootprintCompare.out.diff_fp_ch   // (a, b, fp_diff_bw)

      compare_final = compare_with_diff
        .combine(bindetect_bw_ch, by: [0, 1])   // adds ctcf_fp_a, ctcf_fp_b  → 12 elements
        .combine(diff_fp_ch,      by: [0, 1])   // adds fp_diff_bw             → 13 elements

    } else {
      // Pad with /dev/null so HiCTileVizCompare always receives a 13-element tuple;
      // bash [[ -s ]] check suppresses those args when the file is empty
      compare_final = compare_with_diff.map { a, b, chrom, oA, pA, prA, oB, pB, prB, diff ->
        tuple(a, b, chrom, oA, pA, prA, oB, pB, prB, diff, fp_none, fp_none, fp_none)
      }
    }

    // Extend compare_final with per-group HOMER ATAC peaks BigWigs (or /dev/null).
    // HiCTileVizCompare always receives a 15-element tuple.
    def peaks_none = file('/dev/null')
    def compare_with_peaks

    if (params.run_homer_atac) {
      def peaks_pair_a_ch = peaks_bw_per_group_ch
        .join(pairs_ch.map { pid, a, b -> tuple(a, b) }, by: 0)
        .map { a, pa, b -> tuple(a, b, pa) }
      def peaks_pair_b_ch = peaks_bw_per_group_ch
        .join(pairs_ch.map { pid, a, b -> tuple(b, a) }, by: 0)
        .map { b, pb, a -> tuple(a, b, pb) }
      def peaks_pairs_for_viz = peaks_pair_a_ch.join(peaks_pair_b_ch, by: [0, 1])
      compare_with_peaks = compare_final.combine(peaks_pairs_for_viz, by: [0, 1])
    } else {
      compare_with_peaks = compare_final.map { a, b, chrom, oA, pA, prA, oB, pB, prB, diff, fpA, fpB, fpDiff ->
        tuple(a, b, chrom, oA, pA, prA, oB, pB, prB, diff, fpA, fpB, fpDiff, peaks_none, peaks_none)
      }
    }

    HiCTileVizCompare(compare_with_peaks)

    if (params.run_hic_viz_roi) {
      // Fan out over every ROI in params.hic_viz_rois. Each ROI keeps only the
      // compare row whose chromosome matches it, then the ROI map is prepended so
      // HiCTileVizROI can derive the tile/window from roi.chrom/start_bp/end_bp.
      def roi_list_ch = Channel.fromList(params.hic_viz_rois as List)
      def roi_compare = compare_with_peaks
        .combine(roi_list_ch)
        .filter { a, b, chrom, oA, pA, prA, oB, pB, prB, diff, fpA, fpB, fpDiff, pkA, pkB, roi ->
          chrom == (roi.chrom as String)
        }
        .map { a, b, chrom, oA, pA, prA, oB, pB, prB, diff, fpA, fpB, fpDiff, pkA, pkB, roi ->
          tuple(roi, a, b, chrom, oA, pA, prA, oB, pB, prB, diff, fpA, fpB, fpDiff, pkA, pkB)
        }

      if (params.hic_viz_standardize_scales) {
        // The shared scale can come from two sources; both emit the same
        // shared_scales.json contract that combine() broadcasts onto every ROI
        // row (appended as the 17th tuple element).
        def shared_ch
        if (params.hic_viz_manual_scales) {
          // Manual: take vmin/vmax + track ceilings straight from the config,
          // skipping the scan/reduce auto-max entirely (nothing to measure).
          shared_ch = HiCScaleManual(Channel.value('manual')).shared
        } else {
          // Auto: measure each ROI's scale, then reduce to one shared scale.
          def scan_scales_ch = HiCROIScaleScan(roi_compare)
          shared_ch          = HiCROIScaleReduce(scan_scales_ch.scales.collect()).shared
        }
        HiCTileVizROI(roi_compare.combine(shared_ch))
      } else {
        // No standardization: append a placeholder so the input arity matches;
        // the process skips SCALE_ARGS when the file is the empty placeholder.
        def no_scales = file("${projectDir}/assets/NO_SCALES.json")
        HiCTileVizROI(roi_compare.combine(Channel.value(no_scales)))
      }
    }
  }

  // ── Replicate-level HiC viz: rep-vs-rep heatmaps for within-group QC ──────
  // The per-rep maxATAC + C.Origami chain that feeds these is now invoked
  // unconditionally above (it also powers the group-averaged heatmap viz),
  // so this block reuses prep_rep_ch / pred_rep_ch / origami_rep_ch — DSL2
  // forbids invoking the same process twice in one workflow.
  // TOBIAS and HOMER peaks are not run on replicates; /dev/null placeholders used.
  if (params.run_replicate_hic) {

    if (params.run_hic_tile_viz) {

      // (sample, chrom, origami_dir, prep_dir, pred_dir)
      def bundle_rep = pred_rep_ch
        .join(origami_rep_ch, by: [0, 1])
        .map { s, chrom, prep, pred, orig ->
          tuple(s, chrom, orig, prep, pred)
        }

      // Auto-generate all within-group pairwise replicate comparisons
      def rep_pairs_ch = group_map_ch
        .map { sample, group -> tuple(group, sample) }
        .groupTuple()
        .flatMap { group, samples ->
          def slist = samples*.toString().sort()
          def pairs = []
          for (int i = 0; i < slist.size() - 1; i++) {
            for (int j = i + 1; j < slist.size(); j++) {
              pairs << tuple("${slist[i]}_vs_${slist[j]}", slist[i], slist[j])
            }
          }
          pairs
        }

      rep_pairs_ch.view { pid, a, b -> "rep_pair: $pid  A=$a  B=$b" }

      // BigwigCompareReplicate for replicate ATAC log2 ratio tracks
      // (separate process name required — Nextflow 25+ forbids calling the same process twice)
      // combine(by:0), NOT join: prep_rep_ch has each sample once, but a sample
      // appears as 'a' (or 'b') in multiple within-group pairs, so join keeps only
      // one pair per sample — capping BigwigCompareReplicate at a handful of pairs
      // instead of all C(n,2). combine broadcasts each sample's prep to every pair.
      def rep_bwc_a_ch = prep_rep_ch
        .combine(rep_pairs_ch.map { pid, a, b -> tuple(a, b) }, by: 0)
        .map { a, prep_a, b -> tuple(a, b, prep_a) }
      def rep_bwc_b_ch = prep_rep_ch
        .combine(rep_pairs_ch.map { pid, a, b -> tuple(b, a) }, by: 0)
        .map { b, prep_b, a -> tuple(a, b, prep_b) }
      def rep_pair_preps_ch = rep_bwc_a_ch
        .join(rep_bwc_b_ch, by: [0, 1])
        .map { a, b, prep_a, prep_b -> tuple(a, b, prep_a, prep_b) }

      BigwigCompareReplicate(rep_pair_preps_ch)

      // Build replicate A and B sides (same join pattern as group viz)
      def rep_a_keyed = rep_pairs_ch.map { pid, a, b -> tuple(a, pid, a, b) }
      def rep_b_keyed = rep_pairs_ch.map { pid, a, b -> tuple(b, pid, a, b) }

      // combine(by:0), NOT join — same reason as the group-level A_side/B_side:
      // bundle_rep repeats each sample key once per chrom, and a sample appears in
      // multiple within-group pairs, so join would collapse the cross product and
      // rep_compare_in would be empty (this is why the replicate viz never ran).
      def rep_A_side = bundle_rep
        .combine(rep_a_keyed, by: 0)
        .map { s, chrom, orig, prep, pred, pid, a, b ->
          tuple(pid, a, b, chrom, orig, prep, pred)
        }
      def rep_B_side = bundle_rep
        .combine(rep_b_keyed, by: 0)
        .map { s, chrom, orig, prep, pred, pid, a, b ->
          tuple(pid, a, b, chrom, orig, prep, pred)
        }

      def rep_compare_in = rep_A_side
        .join(rep_B_side, by: [0, 3])
        .map { pid, chrom, a, b, origA, prepA, predA, a2, b2, origB, prepB, predB ->
          tuple(a, b, chrom, origA, prepA, predA, origB, prepB, predB)
        }

      if (params.hic_viz_chrom) {
        def viz_chroms_rep = (params.hic_viz_chrom as String).split(',').collect { it.trim() } as Set
        rep_compare_in = rep_compare_in.filter { a, b, c, oa, pa, pra, ob, pb, prb ->
          viz_chroms_rep.contains(c)
        }
      }

      // Attach replicate ATAC diff bigWigs
      def rep_compare_with_diff = rep_compare_in
        .combine(BigwigCompareReplicate.out.diff_bw_ch, by: [0, 1])

      // /dev/null placeholders for TOBIAS footprints and HOMER peaks (not run on replicates)
      def rep_fp_none = file('/dev/null')
      def rep_compare_with_peaks = rep_compare_with_diff
        .map { a, b, chrom, oA, pA, prA, oB, pB, prB, diff ->
          tuple(a, b, chrom, oA, pA, prA, oB, pB, prB, diff,
                rep_fp_none, rep_fp_none, rep_fp_none,
                rep_fp_none, rep_fp_none)
        }

      HiCTileVizCompareReplicate(rep_compare_with_peaks)
    }
  }
}
