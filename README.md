# Hemoglobin sequence search

Which matches human alpha hemoglobin more closely in this set, a goose alpha chain or a human beta chain?

The goose alpha chain ranked fourth (68.79% identity) and the human beta chain ranked fifth (43.24%). All four alpha chains ranked above all four beta chains. This supports the query's known annotation as **hemoglobin subunit alpha**.

## Run the search

Extract the files into one folder. Open a terminal there and run with Python 3.8 or later.

```sh
python search.py
```

On Windows, try `py search.py` if needed. No extra packages or internet connection are required. The script prints the rankings and replaces [hits.csv](hits.csv) with the scores and aligned sequences for all ten comparisons. [annotations.csv](annotations.csv) contains my interpretation of the top five for the supplied query. It is a separate table and stays unchanged on rerun.

## Search settings and data

- Query in [query.fasta](query.fasta) is [4HHB entity 1](https://www.rcsb.org/fasta/entry/4HHB/display), the 141-residue human hemoglobin alpha chain. The query entry is excluded from the search database.
- Database in [pdb_subset.fasta](pdb_subset.fasta) is a local subset of the public RCSB Protein Data Bank. It includes all protein entities from the six entries below. Each entity appears once even when multiple chains share its sequence.
- The script compares the query against every record using Needleman-Wunsch global alignment. I chose a full-length comparison because the main question concerns complete globin chains.
- An identical pair scores +2, a mismatch scores -1 and each gap position scores -2, including terminal gaps. Traceback prefers diagonal, then up, then left on ties.
- Identity is the number of exact matches divided by all alignment columns, including gaps, multiplied by 100. Ranking uses descending raw score, then ascending entity ID. No score cutoff or masking is applied. The first five hits include the highest-ranked beta chain for comparison.

| Public FASTA source | Proteins | Organism |
| --- | --- | --- |
| [2HHB](https://www.rcsb.org/fasta/entry/2HHB/display) | Hemoglobin alpha and beta | Human |
| [1HDA](https://www.rcsb.org/fasta/entry/1HDA/display) | Hemoglobin alpha and beta | Cattle |
| [2DHB](https://www.rcsb.org/fasta/entry/2DHB/display) | Hemoglobin alpha and beta | Horse |
| [1A4F](https://www.rcsb.org/fasta/entry/1A4F/display) | Hemoglobin alpha and beta | Bar-headed goose |
| [1MBO](https://www.rcsb.org/fasta/entry/1MBO/display) | Myoglobin | Sperm whale |
| [1UBQ](https://www.rcsb.org/fasta/entry/1UBQ/display) | Ubiquitin | Human |

## Best matches

| Rank | PDB entity | Protein | Score | Identity | Interpretation |
| ---: | --- | --- | ---: | ---: | --- |
| 1 | 2HHB_1 | Human alpha | 282 | 100.00% | The same sequence appears in a second structure. |
| 2 | 1HDA_1 | Cattle alpha | 231 | 87.94% | Closest nonhuman hit, with 124 matches. |
| 3 | 2DHB_1 | Horse alpha | 228 | 87.23% | Just one fewer match than cattle. |
| 4 | 1A4F_1 | Goose alpha | 150 | 68.79% | All 141 positions align without gaps. |
| 5 | 2HHB_2 | Human beta | 35 | 43.24% | Only 64 of 148 alignment columns match. |

The cattle and horse scores differ by three points because replacing a match (+2) with a mismatch (-1) costs three points. That small difference is weak evidence for any broader claim about species relationships.

The database was deliberately selected for this comparison. These ranks apply only to these ten records. A global alignment penalizes length differences, especially for the shorter ubiquitin sequence. This is a local search of a PDB subset. It does not provide BLAST E-values or establish a new protein function.
