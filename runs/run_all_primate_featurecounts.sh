#!/usr/bin/env bash
set -Eeuo pipefail

# ============================================================
# Primates: full featureCounts parameter grid
#
# Species: human, chimpanzee, bonobo, macaque
# minimap2: splice/k15, k20, k25
# featureCounts: -s 0, 1, 2
#
# Outputs:
#   12 projected GTF annotations
#   36 multi-sample featureCounts matrices
#   gene-level counts and QC tables
#
# No STAR or minimap2 realignment.
#
# Usage:
#   THREADS=8 bash run_all_primate_featurecounts.sh all
#   THREADS=8 bash run_all_primate_featurecounts.sh bonobo
# ============================================================

ROOT="${ROOT:-/data/new_storage/Ahmad/expression_data}"

MM2_ROOT="${MM2_ROOT:-/data/minimap2_runs/output/splice}"

STAR_ROOT="$ROOT/star_results/bam"

GTF_SOURCE="${GTF_SOURCE:-/data/lncrna/gencode.v49.long_noncoding_RNAs.gtf}"

OUT="$ROOT/featurecounts_review/full_grid"

THREADS="${THREADS:-8}"
SPECIES_SELECTION="${1:-all}"

K_VALUES=(15 20 25)
STRAND_VALUES=(0 1 2)

mkdir -p \
    "$OUT/scripts" \
    "$OUT/annotations" \
    "$OUT/counts" \
    "$OUT/manifests" \
    "$OUT/qc" \
    "$OUT/logs"

STATUS_LOG="$OUT/logs/run_status.tsv"
if [[ ! -e "$STATUS_LOG" ]]; then
    printf 'timestamp\tevent\tspecies\tk\tstrand\tsample\tpath\treason\n' > "$STATUS_LOG"
fi

log_status() {
    local event="$1" species="${2:--}" k="${3:--}" strand="${4:--}"
    local sample="${5:--}" path="${6:--}" reason="${7:--}"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$(date -u +'%Y-%m-%dT%H:%M:%SZ')" \
        "$event" "$species" "$k" "$strand" "$sample" "$path" "$reason" \
        >> "$STATUS_LOG"
}

# ============================================================
# Validation
# ============================================================

if ! [[ "$THREADS" =~ ^[0-9]+$ ]] ||
   (( THREADS < 1 || THREADS > 64 )); then
    echo "ERROR: THREADS must be between 1 and 64"
    exit 1
fi

for CMD in python featureCounts samtools sha256sum; do
    command -v "$CMD" >/dev/null || {
        echo "ERROR: Missing command: $CMD"
        exit 1
    }
done

python -c "import pysam" || {
    echo "ERROR: pysam unavailable in the active environment"
    exit 1
}

[[ -s "$GTF_SOURCE" ]] || {
    echo "ERROR: GENCODE GTF missing: $GTF_SOURCE"
    exit 1
}

case "$SPECIES_SELECTION" in
    all)
        SPECIES_LIST=(human chimpanzee bonobo macaque)
        ;;
    human|chimpanzee|bonobo|macaque)
        SPECIES_LIST=("$SPECIES_SELECTION")
        ;;
    *)
        echo "ERROR: Unknown species: $SPECIES_SELECTION"
        exit 1
        ;;
esac

{
    date -u
    featureCounts -v 2>&1
    samtools --version | head -n 1
    python -c "import pysam; print('pysam', pysam.__version__)"
    printf 'THREADS=%s\n' "$THREADS"
    printf 'GENCODE=%s\n' "$GTF_SOURCE"
    sha256sum "$GTF_SOURCE"
} > "$OUT/qc/software_and_input.txt"

# ============================================================
# Python helper 1: Project human lncRNA exons to assembly
# ============================================================

cat > "$OUT/scripts/project_lncrna.py" <<'PY'
#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
import os
import re
import sys

from collections import Counter, defaultdict
from pathlib import Path

import pysam


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def attributes(value: str) -> dict[str, str]:
    return dict(re.findall(r'(\w+)\s+"([^"]*)"', value))


def load_annotation(path: Path) -> dict[str, dict]:
    transcripts = {}
    exons = defaultdict(set)

    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue

            f = line.rstrip("\n").split("\t")

            if len(f) != 9 or f[2] not in {"transcript", "exon"}:
                continue

            attr = attributes(f[8])
            tx = attr.get("transcript_id", "")

            if not tx:
                continue

            if f[2] == "transcript":
                transcripts[tx] = {
                    "gene_id": attr.get("gene_id", ""),
                    "gene_name": attr.get("gene_name", ""),
                }
            else:
                exons[tx].add(
                    (f[0], int(f[3]), int(f[4]))
                )

    for tx, rec in transcripts.items():
        rec["length"] = sum(
            end - start + 1
            for chrom, start, end in exons[tx]
        )

    return transcripts


def alignment_metrics(
    read,
    query_length: int,
) -> tuple[float, float]:

    if query_length <= 0 or not read.has_tag("NM"):
        return 0.0, 0.0

    cigar = read.cigartuples or []

    aligned_query = sum(
        length
        for op, length in cigar
        if op in {0, 1, 7, 8}
    )

    alignment_columns = sum(
        length
        for op, length in cigar
        if op in {0, 1, 2, 7, 8}
    )

    nm = int(read.get_tag("NM"))

    if (
        alignment_columns <= 0
        or nm < 0
        or nm > alignment_columns
    ):
        return 0.0, 0.0

    coverage = aligned_query / query_length
    identity = (alignment_columns - nm) / alignment_columns

    return coverage, identity


def projected_exons(read) -> list[tuple[int, int]]:
    blocks = []
    position = read.reference_start
    start = None

    for op, length in read.cigartuples or []:
        if op in {0, 2, 7, 8}:  # M, D, =, X
            if start is None:
                start = position
            position += length

        elif op == 3:  # Splice N
            if start is not None and position > start:
                blocks.append((start, position))

            position += length
            start = None

        elif op in {1, 4, 5, 6}:
            continue

        else:
            raise ValueError(
                f"Unsupported CIGAR operation: {op}"
            )

    if start is not None and position > start:
        blocks.append((start, position))

    return blocks


def main() -> None:
    parser = argparse.ArgumentParser()

    parser.add_argument("--gtf", type=Path, required=True)
    parser.add_argument("--bam", type=Path, required=True)
    parser.add_argument("--star-bam", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--qc", type=Path, required=True)

    parser.add_argument(
        "--min-coverage", type=float, default=0.90
    )
    parser.add_argument(
        "--min-identity", type=float, default=0.90
    )
    parser.add_argument(
        "--min-mapq", type=int, default=30
    )
    parser.add_argument(
        "--max-gene-span", type=int, default=1000000
    )

    args = parser.parse_args()

    transcripts = load_annotation(args.gtf)

    primary = {}
    primary_count = Counter()
    supplementary = set()
    secondary_scores = defaultdict(lambda: -1)

    with pysam.AlignmentFile(args.bam, "rb") as mm:
        mm_refs = dict(zip(mm.references, mm.lengths))

        with pysam.AlignmentFile(args.star_bam, "rb") as star:
            star_refs = dict(zip(star.references, star.lengths))

        if mm_refs != star_refs:
            raise SystemExit(
                "ERROR: STAR/minimap2 reference dictionaries differ"
            )

        for read in mm.fetch(until_eof=True):
            if read.is_unmapped:
                continue

            tx = read.query_name.split("|", 1)[0]

            if tx not in transcripts:
                continue

            length = transcripts[tx]["length"]

            coverage, identity = alignment_metrics(
                read, length
            )

            score = (
                int(read.get_tag("AS"))
                if read.has_tag("AS")
                else -1
            )

            if read.is_supplementary:
                supplementary.add(tx)
                continue

            if read.is_secondary:
                if coverage >= 0.90 and identity >= 0.90:
                    secondary_scores[tx] = max(
                        secondary_scores[tx],
                        score,
                    )
                continue

            primary_count[tx] += 1

            record = {
                "chrom": read.reference_name,
                "strand": "-" if read.is_reverse else "+",
                "start": read.reference_start,
                "end": read.reference_end,
                "mapq": read.mapping_quality,
                "score": score,
                "coverage": coverage,
                "identity": identity,
                "length_match": read.query_length == length,
                "exons": projected_exons(read),
            }

            if (
                tx not in primary
                or score > primary[tx]["score"]
            ):
                primary[tx] = record

    status = {}
    accepted = {}

    for tx in sorted(transcripts):
        record = primary.get(tx)

        if record is None:
            reason = "no_primary_alignment"
        elif primary_count[tx] != 1:
            reason = "multiple_primary_alignments"
        elif tx in supplementary:
            reason = "supplementary_alignment"
        elif record["score"] < 0:
            reason = "missing_or_negative_AS"
        elif not record["length_match"]:
            reason = "query_length_mismatch"
        elif record["coverage"] < args.min_coverage:
            reason = "low_coverage"
        elif record["identity"] < args.min_identity:
            reason = "low_identity"
        elif record["mapq"] < args.min_mapq:
            reason = "low_mapq"
        elif (
            secondary_scores[tx]
            >= 0.95 * record["score"]
        ):
            reason = "competing_secondary_alignment"
        elif not record["exons"]:
            reason = "no_projected_exons"
        else:
            reason = "accepted"
            accepted[tx] = record

        status[tx] = reason

    # Gene-level locus consistency.
    by_gene = defaultdict(list)

    for tx in accepted:
        gene = transcripts[tx]["gene_id"].split(".")[0]
        by_gene[gene].append(tx)

    for gene, members in by_gene.items():
        loci = {
            (
                accepted[tx]["chrom"],
                accepted[tx]["strand"],
            )
            for tx in members
        }

        start = min(
            accepted[tx]["start"]
            for tx in members
        )

        end = max(
            accepted[tx]["end"]
            for tx in members
        )

        if len(loci) > 1:
            reason = "inconsistent_gene_locus"
        elif end - start > args.max_gene_span:
            reason = "gene_span_over_1Mb"
        else:
            continue

        for tx in members:
            status[tx] = reason
            del accepted[tx]

    args.output.parent.mkdir(
        parents=True, exist_ok=True
    )

    args.qc.parent.mkdir(
        parents=True, exist_ok=True
    )

    with args.output.open("w") as out:
        for tx in sorted(accepted):
            rec = accepted[tx]

            gene_version = transcripts[tx]["gene_id"]
            gene = gene_version.split(".")[0]

            name = transcripts[tx]["gene_name"].replace(
                '"', ""
            )

            attr = (
                f'gene_id "{gene}"; '
                f'transcript_id "{tx}"; '
                f'gene_name "{name}"; '
                f'original_gene_id "{gene_version}";'
            )

            for start, end in rec["exons"]:
                out.write(
                    f'{rec["chrom"]}\tminimap2_projected'
                    f'\texon\t{start + 1}\t{end}\t.\t'
                    f'{rec["strand"]}\t.\t{attr}\n'
                )

    with args.qc.open("w", newline="") as out:
        writer = csv.writer(
            out, delimiter="\t"
        )

        writer.writerow([
            "transcript_id",
            "gene_id",
            "gene_name",
            "status",
            "coverage",
            "identity",
            "mapq",
        ])

        for tx in sorted(transcripts):
            rec = primary.get(tx, {})

            writer.writerow([
                tx,
                transcripts[tx]["gene_id"],
                transcripts[tx]["gene_name"],
                status[tx],
                rec.get("coverage", ""),
                rec.get("identity", ""),
                rec.get("mapq", ""),
            ])

    genes = {
        transcripts[tx]["gene_id"].split(".")[0]
        for tx in accepted
    }

    print("Input transcripts:", len(transcripts))
    print("Accepted transcripts:", len(accepted))
    print("Accepted genes:", len(genes))

    for key, value in sorted(
        Counter(status.values()).items()
    ):
        print(f"{key}: {value}")

    if not accepted:
        raise SystemExit(
            "ERROR: No transcripts accepted"
        )


if __name__ == "__main__":
    main()
PY

# ============================================================
# Python helper 2: Export clean gene-level count matrix
# ============================================================

cat > "$OUT/scripts/export_counts.py" <<'PY'
#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
import os
import sys

from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()

    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)

    args = parser.parse_args()

    args.outdir.mkdir(
        parents=True, exist_ok=True
    )

    with args.manifest.open() as handle:
        samples = list(
            csv.DictReader(handle, delimiter="\t")
        )

    expected = {
        str(Path(r["bam_path"]).resolve()): r["sample_id"]
        for r in samples
    }

    if len(expected) != len(samples):
        raise SystemExit(
            "ERROR: Duplicate sample BAM paths"
        )

    ids = [r["sample_id"] for r in samples]

    if len(ids) != len(set(ids)):
        raise SystemExit(
            "ERROR: Duplicate sample IDs"
        )

    count_output = args.outdir / "gene_counts.tsv.gz"
    gene_output = args.outdir / "gene_features.tsv.gz"
    detect_output = args.outdir / "gene_detection.tsv.gz"
    sample_output = args.outdir / "sample_detection.tsv"
    qc_output = args.outdir / "assignment_qc.tsv"

    with args.raw.open() as handle:
        reader = csv.reader(
            (line for line in handle if not line.startswith("#")),
            delimiter="\t",
        )

        header = next(reader)

        if header[:6] != [
            "Geneid", "Chr", "Start",
            "End", "Strand", "Length",
        ]:
            raise SystemExit(
                "ERROR: Unexpected featureCounts header"
            )

        output_paths = [
            str(Path(x).resolve())
            for x in header[6:]
        ]

        if (
            len(output_paths) != len(expected)
            or set(output_paths) != set(expected)
        ):
            raise SystemExit(
                "ERROR: featureCounts sample columns "
                "do not match sample manifest"
            )

        ordered_ids = [
            expected[path]
            for path in output_paths
        ]

        sample_zero = [0] * len(ordered_ids)
        sample_five = [0] * len(ordered_ids)
        sample_ten = [0] * len(ordered_ids)

        seen_genes = set()

        with (
            gzip.open(count_output, "wt") as counts,
            gzip.open(gene_output, "wt") as features,
            gzip.open(detect_output, "wt") as detection,
        ):
            count_writer = csv.writer(
                counts, delimiter="\t"
            )
            feature_writer = csv.writer(
                features, delimiter="\t"
            )
            detection_writer = csv.writer(
                detection, delimiter="\t"
            )

            count_writer.writerow(
                ["gene_id", *ordered_ids]
            )

            feature_writer.writerow([
                "gene_id", "chr", "start", "end",
                "strand", "effective_exonic_length_bp",
            ])

            detection_writer.writerow([
                "gene_id",
                "samples_gt0",
                "samples_ge5",
                "samples_ge10",
            ])

            for row in reader:
                if not row:
                    continue

                if len(row) != len(header):
                    raise SystemExit(
                        "ERROR: Malformed count row"
                    )

                gene = row[0]
                length = int(row[5])

                if gene in seen_genes:
                    raise SystemExit(
                        f"ERROR: Duplicate gene: {gene}"
                    )
                seen_genes.add(gene)

                if length <= 0:
                    raise SystemExit(
                        f"ERROR: Invalid feature length: {gene}"
                    )

                values = [
                    int(value)
                    for value in row[6:]
                ]

                count_writer.writerow(
                    [gene, *values]
                )

                feature_writer.writerow(
                    row[:6]
                )

                n0 = sum(v > 0 for v in values)
                n5 = sum(v >= 5 for v in values)
                n10 = sum(v >= 10 for v in values)

                detection_writer.writerow(
                    [gene, n0, n5, n10]
                )

                for index, value in enumerate(values):
                    sample_zero[index] += value > 0
                    sample_five[index] += value >= 5
                    sample_ten[index] += value >= 10

    with sample_output.open("w", newline="") as handle:
        writer = csv.writer(
            handle, delimiter="\t"
        )

        writer.writerow([
            "sample_id",
            "genes_gt0",
            "genes_ge5",
            "genes_ge10",
        ])

        for index, sample in enumerate(ordered_ids):
            writer.writerow([
                sample,
                sample_zero[index],
                sample_five[index],
                sample_ten[index],
            ])

    with args.summary.open() as handle:
        reader = csv.reader(
            handle, delimiter="\t"
        )
        summary_header = next(reader)
        summary_paths = [
            str(Path(x).resolve())
            for x in summary_header[1:]
        ]

        if summary_paths != output_paths:
            raise SystemExit(
                "ERROR: Summary columns differ from count matrix"
            )

        with qc_output.open("w", newline="") as out:
            writer = csv.writer(
                out, delimiter="\t"
            )

            writer.writerow([
                "sample_id",
                "status",
                "fragments",
            ])

            for row in reader:
                if not row:
                    continue

                for sample, value in zip(
                    ordered_ids, row[1:]
                ):
                    writer.writerow(
                        [sample, row[0], value]
                    )

    print("Genes:", len(seen_genes))
    print("Samples:", len(ordered_ids))
    print("Counts:", count_output)
    print("Features:", gene_output)
    print("Assignment QC:", qc_output)


if __name__ == "__main__":
    main()
PY

# ============================================================
# Species mapping
# ============================================================

get_assembly() {
    case "$1" in
        human) echo "H9T2Thap1" ;;
        chimpanzee) echo "mPanTro3v20pri" ;;
        bonobo) echo "mPanPan1v20pri" ;;
        macaque) echo "Mmul10" ;;
        *) return 1 ;;
    esac
}

# ============================================================
# Main analysis
# ============================================================

for SPECIES in "${SPECIES_LIST[@]}"; do

    ASSEMBLY="$(get_assembly "$SPECIES")"
    BAM_DIR="$STAR_ROOT/$SPECIES"

    echo
    echo "============================================"
    echo "SPECIES: $SPECIES"
    echo "ASSEMBLY: $ASSEMBLY"
    echo "============================================"

    [[ -d "$BAM_DIR" ]] || {
        echo "ERROR: Missing STAR directory: $BAM_DIR"
        exit 1
    }

    # Collect every RNA-seq sample for this species.
    mapfile -d '' BAMS < <(
        find "$BAM_DIR" -type f \
            -name '*_Aligned.sortedByCoord.out.bam' \
            -print0 | sort -z
    )

    if (( ${#BAMS[@]} == 0 )); then
        echo "ERROR: No BAM files for $SPECIES"
        exit 1
    fi

    SAMPLE_MANIFEST="$OUT/manifests/${SPECIES}_samples.tsv"

    printf 'sample_id\tbam_path\tbam_bytes\tbam_mtime\n' \
        > "$SAMPLE_MANIFEST"

    declare -A SEEN_SAMPLE=()
    VALID_BAMS=()
    SKIPPED_BAMS=0

    for BAM in "${BAMS[@]}"; do
        SAMPLE="$(basename "$(dirname "$BAM")")"

        if [[ -n "${SEEN_SAMPLE[$SAMPLE]:-}" ]]; then
            echo "WARNING: Duplicate sample ID; skipping: $SAMPLE"
            log_status "SKIP_BAD_BAM" "$SPECIES" "-" "-" "$SAMPLE" "$BAM" "duplicate_sample_id"
            ((SKIPPED_BAMS+=1))
            continue
        fi

        SEEN_SAMPLE["$SAMPLE"]=1

        EXPECTED="${SAMPLE}_Aligned.sortedByCoord.out.bam"

        if [[ "$(basename "$BAM")" != "$EXPECTED" ]]; then
            echo "WARNING: Unexpected BAM filename; skipping: $BAM"
            log_status "SKIP_BAD_BAM" "$SPECIES" "-" "-" "$SAMPLE" "$BAM" "unexpected_filename"
            ((SKIPPED_BAMS+=1))
            continue
        fi

        if ! samtools quickcheck -q "$BAM"; then
            echo "WARNING: Invalid BAM; skipping: $BAM"
            log_status "SKIP_BAD_BAM" "$SPECIES" "-" "-" "$SAMPLE" "$BAM" "samtools_quickcheck_failed"
            ((SKIPPED_BAMS+=1))
            continue
        fi

        VALID_BAMS+=("$BAM")
        printf '%s\t%s\t%s\t%s\n' \
            "$SAMPLE" \
            "$BAM" \
            "$(stat -c %s "$BAM")" \
            "$(stat -c %Y "$BAM")" \
            >> "$SAMPLE_MANIFEST"
    done

    unset SEEN_SAMPLE
    BAMS=("${VALID_BAMS[@]}")
    unset VALID_BAMS

    if (( ${#BAMS[@]} == 0 )); then
        echo "WARNING: No valid BAM files remain for $SPECIES; skipping species."
        log_status "SKIP_SPECIES" "$SPECIES" "-" "-" "-" "$BAM_DIR" "no_valid_bams"
        continue
    fi

    echo "RNA-seq samples kept: ${#BAMS[@]}"
    echo "RNA-seq BAMs skipped: $SKIPPED_BAMS"

    # Reference dictionary checks for all STAR BAMs.
    python - "$SAMPLE_MANIFEST" <<'PY'
#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import os
import sys

import pysam


with open(sys.argv[1]) as handle:
    samples = list(
        csv.DictReader(handle, delimiter="\t")
    )

reference = None

for sample in samples:
    with pysam.AlignmentFile(sample["bam_path"], "rb") as bam:
        current = dict(zip(bam.references, bam.lengths))

    if reference is None:
        reference = current
    elif current != reference:
        raise SystemExit(
            "ERROR: Inconsistent STAR references "
            f"for sample {sample['sample_id']}"
        )

print("STAR reference consistency: PASS")
print("Contigs:", len(reference or {}))
PY

    # ========================================================
    # Generate projected GTF for each minimap2 k.
    # ========================================================

    for K in "${K_VALUES[@]}"; do

        echo
        echo "--------------------------------------------"
        echo "$SPECIES / minimap2 k=$K"
        echo "--------------------------------------------"

        MM2_BAM="$MM2_ROOT/k${K}/human_lncRNA_vs_${ASSEMBLY}.splice.k${K}.sorted.bam"

        [[ -s "$MM2_BAM" ]] || {
            echo "ERROR: Missing minimap2 BAM: $MM2_BAM"
            exit 1
        }

        samtools quickcheck -q "$MM2_BAM" || {
            echo "ERROR: Invalid minimap2 BAM: $MM2_BAM"
            exit 1
        }

        GTF_OUT="$OUT/annotations/${SPECIES}_k${K}.gtf"
        GTF_QC="$OUT/qc/${SPECIES}_k${K}_projection.tsv"
        GTF_LOG="$OUT/logs/${SPECIES}_k${K}_projection.log"

        # Keep every projected GTF separately.
        python "$OUT/scripts/project_lncrna.py" \
            --gtf "$GTF_SOURCE" \
            --bam "$MM2_BAM" \
            --star-bam "${BAMS[0]}" \
            --output "$GTF_OUT" \
            --qc "$GTF_QC" \
            2>&1 | tee "$GTF_LOG"

        [[ -s "$GTF_OUT" ]] || {
            echo "ERROR: Empty projected GTF"
            exit 1
        }

        # ====================================================
        # Count all samples for strands 0, 1, 2.
        # ====================================================

        for STRAND in "${STRAND_VALUES[@]}"; do

            CONDITION_DIR="$OUT/counts/$SPECIES/k${K}/strand${STRAND}"

            mkdir -p "$CONDITION_DIR"

            RAW="$CONDITION_DIR/featureCounts.txt"
            SUMMARY="${RAW}.summary"
            DONE="$CONDITION_DIR/.complete.sha256"

            LOG="$OUT/logs/${SPECIES}_k${K}_s${STRAND}.log"

            # Fingerprint settings, annotation, BAM inventory
            # and script contents for safe reruns.
            SIGNATURE="$(
                {
                    sha256sum "$0"
                    sha256sum "$GTF_OUT"
                    sha256sum "$SAMPLE_MANIFEST"
                    featureCounts -v 2>&1
                    printf 'strand=%s\n' "$STRAND"
                    printf 'threads=%s\n' "$THREADS"
                    printf '%s\n' '-p --countReadPairs -B -C -Q 10'
                } | sha256sum | awk '{print $1}'
            )"

            # If the final outputs already exist and are non-empty, do not
            # recompute this condition. Record the skip persistently.
            if [[ -s "$RAW" ]] &&
               [[ -s "$SUMMARY" ]] &&
               [[ -s "$CONDITION_DIR/gene_counts.tsv.gz" ]] &&
               [[ -s "$CONDITION_DIR/gene_features.tsv.gz" ]] &&
               [[ -s "$CONDITION_DIR/assignment_qc.tsv" ]]; then

                echo "SKIP existing output: $SPECIES k=$K strand=$STRAND"
                log_status "SKIP_EXISTING_OUTPUT" "$SPECIES" "$K" "$STRAND" \
                    "-" "$CONDITION_DIR" "required_outputs_already_exist"
                continue
            fi

            echo
            echo "============================================"
            echo "COUNTING: $SPECIES k=$K strand=$STRAND"
            echo "SAMPLES: ${#BAMS[@]}"
            echo "THREADS: $THREADS"
            echo "============================================"

            rm -f "$DONE"

            TMP="$CONDITION_DIR/.featureCounts_inprogress.txt"

            rm -f "$TMP" "${TMP}.summary"

            if ! featureCounts \
                -T "$THREADS" \
                -p \
                --countReadPairs \
                -B \
                -C \
                -Q 10 \
                -s "$STRAND" \
                -t exon \
                -g gene_id \
                -a "$GTF_OUT" \
                -o "$TMP" \
                "${BAMS[@]}" \
                > "$LOG" 2>&1; then

                echo "ERROR: featureCounts failed."
                echo "Check: $LOG"
                exit 1
            fi

            [[ -s "$TMP" && -s "${TMP}.summary" ]] || {
                echo "ERROR: Missing featureCounts outputs"
                exit 1
            }

            mv "$TMP" "$RAW"
            mv "${TMP}.summary" "$SUMMARY"

            # Convert full-path BAM column labels to sample IDs.
            python "$OUT/scripts/export_counts.py" \
                --raw "$RAW" \
                --summary "$SUMMARY" \
                --manifest "$SAMPLE_MANIFEST" \
                --outdir "$CONDITION_DIR"

            {
                printf 'species=%s\n' "$SPECIES"
                printf 'assembly=%s\n' "$ASSEMBLY"
                printf 'minimap2_k=%s\n' "$K"
                printf 'minimap2_preset=splice\n'
                printf 'featureCounts_strand=%s\n' "$STRAND"
                printf 'threads=%s\n' "$THREADS"
                printf 'sample_count=%s\n' "${#BAMS[@]}"
                printf 'annotation=%s\n' "$GTF_OUT"
                printf 'minimap2_bam=%s\n' "$MM2_BAM"
                printf 'input_gtf=%s\n' "$GTF_SOURCE"
                printf 'counting=-p --countReadPairs -B -C -Q 10\n'
                printf 'annotation_sha256=%s\n' \
                    "$(sha256sum "$GTF_OUT" | awk '{print $1}')"
            } > "$CONDITION_DIR/run_metadata.txt"

            printf '%s\n' "$SIGNATURE" > "$DONE"

            echo "COMPLETED: $SPECIES k=$K strand=$STRAND"
            log_status "COMPLETED" "$SPECIES" "$K" "$STRAND" \
                "-" "$CONDITION_DIR" "success"

        done
    done

done

echo
echo "============================================"
echo "ALL REQUESTED FEATURECOUNTS RUNS COMPLETED"
echo "============================================"
echo "Output: $OUT"
echo
echo "Check counts with:"
echo "find \"$OUT/counts\" -name .complete.sha256 | wc -l"
echo
echo "Expected total for all four species: 36"

