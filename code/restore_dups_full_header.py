#!/usr/bin/env python3
import sys
from collections import defaultdict, deque


def load_full_headers(orig_fasta):
    id_to_headers = defaultdict(deque)
    with open(orig_fasta, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith(">"):
                full_header = line.rstrip("\r\n")
                seq_id = full_header[1:].split()[0]
                id_to_headers[seq_id].append(full_header)
    return id_to_headers


def load_dup_map(dup_path):
    rep_to_dups = {}
    with open(dup_path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if not line or "\t" not in line:
                continue
            _, ids_str = line.split("\t", 1)
            ids = [x.strip() for x in ids_str.split(", ") if x.strip()]
            if len(ids) > 1:
                rep_to_dups[ids[0]] = ids[1:]
    return rep_to_dups


def stream_fasta(path):
    header = None
    seq_chunks = []
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_chunks)
                header = line
                seq_chunks = []
            else:
                seq_chunks.append(line.strip())
        if header is not None:
            yield header, "".join(seq_chunks)


def main():
    if len(sys.argv) != 5:
        sys.exit("Usage: python restore_dups_full_header.py <unique_aligned> <dup_map> <orig_fasta> <out_fasta>")

    aligned_path, dup_path, orig_path, out_path = sys.argv[1:5]
    id_to_headers = load_full_headers(orig_path)
    rep_to_dups = load_dup_map(dup_path)

    total_written = 0
    restored_count = 0

    with open(out_path, "w", encoding="utf-8") as out:
        for header, seq in stream_fasta(aligned_path):
            full_name = header[1:].strip()
            seq_id = full_name.split()[0]
            rep_header = id_to_headers[seq_id].popleft() if id_to_headers.get(seq_id) else header
            out.write(f"{rep_header}\n{seq}\n")
            total_written += 1

            dups = rep_to_dups.get(seq_id) or rep_to_dups.get(full_name)
            if dups:
                for dup_id in dups:
                    dup_key = dup_id.split()[0]
                    dup_header = id_to_headers[dup_key].popleft() if id_to_headers.get(dup_key) else f">{dup_id}"
                    out.write(f"{dup_header}\n{seq}\n")
                    total_written += 1
                    restored_count += 1

    print(f"[Restore] Completed! Wrote {total_written} sequence(s) in total (restored {restored_count} duplicate sequence(s)).")


if __name__ == "__main__":
    main()
