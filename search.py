"""Compare one query with every protein in a small PDB FASTA database."""

import csv
from pathlib import Path

MATCH = 2
MISMATCH = -1
GAP = -2
ROOT = Path(__file__).resolve().parent


def read_fasta(path):
    records = {}
    with path.open() as source:
        for line in source:
            line = line.strip()
            if line.startswith(">"):
                entity = line[1:].split("|")[0]
                records[entity] = ""
            elif line:
                records[entity] += line.upper()
    return records


def align(query, target):
    """Needleman-Wunsch global alignment with a linear gap penalty."""
    m, n = len(query), len(target)
    score = [[0] * (n + 1) for _ in range(m + 1)]
    for i in range(m + 1):
        score[i][0] = i * GAP
    for j in range(n + 1):
        score[0][j] = j * GAP

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            pair = MATCH if query[i-1] == target[j-1] else MISMATCH
            score[i][j] = max(score[i-1][j-1] + pair,
                              score[i-1][j] + GAP,
                              score[i][j-1] + GAP)

    # Trace back from the bottom right to recover the aligned sequences.
    a, b = [], []
    i, j = m, n
    while i or j:
        if i and j:
            pair = MATCH if query[i-1] == target[j-1] else MISMATCH
            if score[i][j] == score[i-1][j-1] + pair:
                a.append(query[i-1])
                b.append(target[j-1])
                i -= 1
                j -= 1
                continue
        if i and score[i][j] == score[i-1][j] + GAP:
            a.append(query[i-1])
            b.append("-")
            i -= 1
        else:
            a.append("-")
            b.append(target[j-1])
            j -= 1
    return score[m][n], "".join(reversed(a)), "".join(reversed(b))


def main():
    (query_id, query), = read_fasta(ROOT / "query.fasta").items()
    database = read_fasta(ROOT / "pdb_subset.fasta")
    hits = []
    for entity, target in database.items():
        score, a, b = align(query, target)
        matches = sum(x == y for x, y in zip(a, b))
        gaps = a.count("-") + b.count("-")
        identity = 100 * matches / len(a)
        hits.append([query_id, entity, score, matches, len(a), gaps,
                     f"{identity:.2f}", a, b])

    hits.sort(key=lambda row: (-row[2], row[1]))
    with (ROOT / "hits.csv").open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(["rank", "query", "hit", "score", "matches", "columns",
                         "gap_columns", "identity_pct", "aligned_query", "aligned_hit"])
        for rank, hit in enumerate(hits, 1):
            writer.writerow([rank] + hit)
            print(rank, hit[1], hit[2], hit[6] + "%")


if __name__ == "__main__":
    main()
