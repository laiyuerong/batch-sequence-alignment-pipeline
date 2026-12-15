#!/usr/bin/env bash
set -euo pipefail

# Automatically resolve the script directory and project root regardless of working directory
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(dirname "$SCRIPT_DIR")"

# ================= Directories & Parameters =================
RAW_DIR="${BASE_DIR}/rawdata"
REF_DIR="${BASE_DIR}/refseq"
META_DIR="${BASE_DIR}/metadata"
RES_DIR="${BASE_DIR}/results"

THREADS=8
BATCH_SIZE=20000
# ============================================================

mkdir -p "$RES_DIR"
LOG_FILE="${RES_DIR}/pipeline.log"

# Reset previous log (remove ': > "$LOG_FILE"' if you prefer appending across runs)
: > "$LOG_FILE"
exec > >(tee -a "$LOG_FILE") 2>&1

echo "============================================================"
echo "Pipeline start time: $(date '+%F %T')"
echo "Project root dir:    ${BASE_DIR}"
echo "============================================================"

# ------------------------------------------------------------
# Step 1: Merge FASTA files under ./rawdata
# ------------------------------------------------------------
echo -e "\n>>> [Step 1] Merging FASTA files (${RAW_DIR})..."
TMP_MERGED="${RES_DIR}/tmp_merged_raw.fasta"
mapfile -t FASTA_FILES < <(find "$RAW_DIR" -maxdepth 1 -type f \( -name "*.fasta" -o -name "*.fa" -o -name "*.fas" \) | sort)

if [ "${#FASTA_FILES[@]}" -eq 0 ]; then
    echo "Error: No .fasta/.fa/.fas files found in ${RAW_DIR}!"
    exit 1
fi

echo "Found ${#FASTA_FILES[@]} sequence file(s); merging (ensuring trailing newlines)..."
awk '1' "${FASTA_FILES[@]}" > "$TMP_MERGED"
echo "Merged raw sequence stats:"
seqkit stats "$TMP_MERGED"

# ------------------------------------------------------------
# Step 2: Merge .xls files under ./metadata -> ./results/metadata.txt & metadata.xlsx
# ------------------------------------------------------------
echo -e "\n>>> [Step 2] Merging metadata (${META_DIR} -> ${RES_DIR})..."
python "${SCRIPT_DIR}/merge_xls_meta.py" \
    "$META_DIR" \
    "${RES_DIR}/metadata.txt" \
    "${RES_DIR}/metadata.xlsx"

# ------------------------------------------------------------
# Step 3: Validate reference sequence
# ------------------------------------------------------------
echo -e "\n>>> [Step 3] Checking reference sequence (${REF_DIR})..."
mapfile -t REF_FILES < <(find "$REF_DIR" -maxdepth 1 -type f \( -name "*.fasta" -o -name "*.fa" -o -name "*.fas" \) | sort)
if [ "${#REF_FILES[@]}" -ne 1 ]; then
    echo "Error: ${REF_DIR} must contain exactly 1 reference FASTA file, found ${#REF_FILES[@]}."
    exit 1
fi
REF_SRC="${REF_FILES[0]}"
TMP_REF="${RES_DIR}/tmp_ref.fasta"
cp "$REF_SRC" "$TMP_REF"

echo "Reference sequence stats (${REF_SRC}):"
seqkit stats "$TMP_REF"

# ------------------------------------------------------------
# Step 4: Sequence cleaning (logging removals) & deduplication stats
# ------------------------------------------------------------
echo -e "\n>>> [Step 4] Cleaning sequences and deduplicating..."
TMP_CLEANED="${RES_DIR}/tmp_cleaned.fasta"
TMP_UNIQUE="${RES_DIR}/tmp_unique.fasta"
TMP_DUP="${RES_DIR}/tmp_dup_map.txt"

# 4.1 Remove stop codon symbols '*' and empty sequences, with detailed logging
python - "$TMP_MERGED" "$TMP_CLEANED" << 'PYEOF'
import sys

in_path, out_path = sys.argv[1], sys.argv[2]
total_seqs = 0
star_seqs = 0
star_chars = 0
empty_seqs = 0
star_examples = []
empty_examples = []

def write_record(out, header, seq):
    global total_seqs, star_seqs, star_chars, empty_seqs
    total_seqs += 1
    stars = seq.count("*")
    if stars > 0:
        star_seqs += 1
        star_chars += stars
        if len(star_examples) < 5:
            star_examples.append(f"{header[1:].split()[0]} (removed {stars} '*')")
        seq = seq.replace("*", "")
    if not seq:
        empty_seqs += 1
        if len(empty_examples) < 5:
            empty_examples.append(header[1:].split()[0])
        return
    out.write(f"{header}\n{seq}\n")

with open(in_path, "r", encoding="utf-8", errors="replace") as fin, \
     open(out_path, "w", encoding="utf-8") as fout:
    header = None
    chunks = []
    for line in fin:
        line = line.rstrip("\r\n")
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                write_record(fout, header, "".join(chunks))
            header = line
            chunks = []
        else:
            chunks.append(line.strip())
    if header is not None:
        write_record(fout, header, "".join(chunks))

print(f"[Clean] Total input sequences:              {total_seqs}")
print(f"[Clean] Sequences containing '*':           {star_seqs} (removed {star_chars} '*' chars in total)")
print(f"[Clean] Empty sequences discarded:          {empty_seqs}")
print(f"[Clean] Sequences retained after cleaning:  {total_seqs - empty_seqs}")
if star_examples:
    print("[Clean] Examples of sequences cleaned of '*' (up to 5):")
    for ex in star_examples:
        print(f"        - {ex}")
if empty_examples:
    print("[Clean] Examples of discarded empty sequences (up to 5):")
    for ex in empty_examples:
        print(f"        - {ex}")
PYEOF

# 4.2 Deduplicate identical sequences and report redundancy statistics
seqkit rmdup -s -o "$TMP_UNIQUE" -D "$TMP_DUP" "$TMP_CLEANED"

python - "$TMP_CLEANED" "$TMP_UNIQUE" "$TMP_DUP" << 'PYEOF'
import sys

def count_fasta(path):
    n = 0
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith(">"):
                n += 1
    return n

clean_n = count_fasta(sys.argv[1])
uniq_n = count_fasta(sys.argv[2])
dup_removed = clean_n - uniq_n
dup_rate = (dup_removed / clean_n * 100) if clean_n > 0 else 0.0

dup_groups = []
with open(sys.argv[3], "r", encoding="utf-8", errors="replace") as f:
    for line in f:
        line = line.rstrip("\r\n")
        if not line or "\t" not in line:
            continue
        cnt_str, ids_str = line.split("\t", 1)
        cnt = int(cnt_str.strip())
        rep_id = ids_str.split(", ")[0].strip()
        dup_groups.append((cnt, rep_id))

dup_groups.sort(key=lambda x: x[0], reverse=True)

print(f"[Dedup] Total cleaned sequences:            {clean_n}")
print(f"[Dedup] Unique sequences after dedup:       {uniq_n}")
print(f"[Dedup] Redundant duplicates removed:       {dup_removed} ({dup_rate:.2f}% of total)")
print(f"[Dedup] Clusters with duplicate sequences:  {len(dup_groups)}")
if dup_groups:
    print("[Dedup] Top 5 most frequent representative sequences:")
    for cnt, rep_id in dup_groups[:5]:
        print(f"        - {rep_id}: {cnt} occurrences")
PYEOF

echo "Unique sequence stats after deduplication:"
seqkit stats "$TMP_UNIQUE"

# ------------------------------------------------------------
# Step 5: Batch reference-guided alignment & duplicate restoration
# ------------------------------------------------------------
echo -e "\n>>> [Step 5] Running batch reference alignment (Batch Size = ${BATCH_SIZE}, Threads = ${THREADS})..."
TMP_BATCH_DIR="${RES_DIR}/tmp_batches"
TMP_ALN_DIR="${RES_DIR}/tmp_aligned_batches"
TMP_UNIQUE_ALN="${RES_DIR}/tmp_unique_aligned.fasta"
FINAL_ALN="${RES_DIR}/aligned.fasta"

rm -rf "$TMP_BATCH_DIR" "$TMP_ALN_DIR"
mkdir -p "$TMP_BATCH_DIR" "$TMP_ALN_DIR"
seqkit split -s "$BATCH_SIZE" "$TMP_UNIQUE" -O "$TMP_BATCH_DIR"

: > "$TMP_UNIQUE_ALN"
batch_idx=0
for batch in "$TMP_BATCH_DIR"/*.fasta; do
    [ -e "$batch" ] || continue
    batch_idx=$((batch_idx + 1))
    base=$(basename "$batch")
    tmp_out="${TMP_ALN_DIR}/${base}"
    echo "--- Aligning batch ${batch_idx}: ${base} ($(date '+%F %T')) ---"

    mafft --thread "$THREADS" --6merpair --keeplength --add "$batch" "$TMP_REF" > "$tmp_out" 2>/dev/null
    # Drop the first sequence (the mounted reference) from each batch to avoid duplicating the reference
    seqkit range -r 2:-1 "$tmp_out" >> "$TMP_UNIQUE_ALN"
done

echo "Unique sequence alignment stats:"
seqkit stats "$TMP_UNIQUE_ALN"

echo -e "\n>>> [Step 5.2] Restoring duplicate sequences with full headers..."
python "${SCRIPT_DIR}/restore_dups_full_header.py" "$TMP_UNIQUE_ALN" "$TMP_DUP" "$TMP_CLEANED" "$FINAL_ALN"

echo "Final alignment file (aligned.fasta) stats:"
seqkit stats "$FINAL_ALN"

# ------------------------------------------------------------
# Step 6: Clean up intermediate files
# ------------------------------------------------------------
echo -e "\n>>> [Step 6] Cleaning up temporary files..."
rm -rf "$TMP_BATCH_DIR" "$TMP_ALN_DIR"
rm -f "$TMP_MERGED" "$TMP_REF" "$TMP_CLEANED" "$TMP_UNIQUE" "$TMP_DUP" "$TMP_UNIQUE_ALN"

echo "============================================================"
echo "Pipeline finished at: $(date '+%F %T')"
echo "Final outputs (in ${RES_DIR}):"
echo "  - Aligned sequences: ${FINAL_ALN}"
echo "  - Metadata (TSV):    ${RES_DIR}/metadata.txt"
echo "  - Metadata (Excel):  ${RES_DIR}/metadata.xlsx"
echo "  - Pipeline log:      ${LOG_FILE}"
echo "============================================================"
