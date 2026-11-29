# Companion: A four-point criterion for convex–concave curves through data with error bounds

Companion repository for the article **"A four-point criterion for convex–concave curves through data with error bounds"** (Ferdinand M. Schessl, 2026).

The article shows that, for values at finitely many sample points with intervals of admissible error, a continuous function that is convex up to some point, concave from there on, and passes through all intervals exists if and only if no four of the intervals force a valley. Section 4 of the article reports four evaluations of measured records: tensile records of wood and sorption records. This repository contains the files that document these evaluations: for each evaluation an English rendering of the rules, which were written down in German before the evaluation was run, the result table, a program that reproduces the result table from the archived data, control computations on artificial records, and the logs of the programs; further the vertices of the polygons that were verified in exact arithmetic, with a separate program that checks them, the evaluation of a stability study that gave the empirical error envelope used for the sorption records, and the programs that compare the statements of Section 2 of the article with direct computation.

## Contents

| Path | What |
|------|------|
| `README.txt` | Description of the files: contents, data, requirements, how to run, what the runs reproduce, arms of the evaluations, words and columns of the tables |
| `specifications/` | English renderings of the rules of the four specifications, which were written in German before the evaluations were run; each rendering states the checksum of its specification and the checksum of the checksum list that contains it; the other four files are the proofs of the time stamps of these lists (8 files) |
| `tables/` | Result tables of the four evaluations, one line per record and arm (4 files) |
| `programs/` | The 15 programs that are run: four evaluation programs, each reproducing one result table; four control programs; four comparison programs; the check of the polygons; the evaluation of the stability study; the program that collects the numbers of the article. Further the 13 modules they use and the two lists of tensile records (30 files) |
| `logs/` | Logs of the programs (15 files) |
| `polygons/` | Vertices of the polygons verified in exact arithmetic, one file per polygon (603 files) |
| `sorption_budget/` | Runs of the stability study with their ranges (1 file) |
| `numbers/` | Numbers read by the sources of the article and of the supplement, with their origin (2 files) |

## Data

The programs read three openly archived data sets, which are not duplicated here.

| Data set | Identifier |
|----------|------------|
| Tensile records | https://doi.org/10.5281/zenodo.18340365 |
| Sorption records | https://doi.org/10.2737/RDS-2025-0010 |
| Stability study | https://doi.org/10.2737/RDS-2024-0025 |

`README.txt`, Section 3, names the archives and the files that are read and states the checksum of the workbook of the tensile records. For the sorption records and for the runs of the stability study the programs form one checksum per folder from the names and the checksums of the files; these two values are listed in `programs/common.py`.

## Reproduction

Requirements: Python 3.12 or later with NumPy; compare_tube_test.py and compare_four_point.py also need SciPy.

`README.txt`, Sections 5 and 6, gives the commands, the order of the runs, the run times and the checksums of the four result tables. Each of the four evaluation programs compares the table it writes with the listed checksum, and each of the 15 programs that are run ends with the line `RESULT: PASS` if all of its checks hold.

## Citation

```bibtex
@unpublished{schessl2026fourpoint,
  author = {Schessl, Ferdinand M.},
  title  = {A four-point criterion for convex--concave curves through data with error bounds},
  year   = {2026},
  note   = {Manuscript}
}
```

## License

MIT (see `LICENSE`). The three data sets referenced above remain under the terms of their archives.
