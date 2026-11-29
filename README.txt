SUPPLEMENTARY FILES: SPECIFICATIONS, TABLES, PROGRAMS AND LOGS

Article:  A four-point criterion for convex-concave curves through data with error bounds
Author:   Ferdinand M. Schessl


1. PURPOSE

The files document the four evaluations of measured records reported in Section 4 of the article and in its
supplement. For each evaluation they contain an English rendering of the rules that were written down in German
before the evaluation was run, the result table, a program that reproduces the result table from the archived data,
control computations on artificial records, and the logs of the programs. They further contain the vertices of the
polygons that were verified in exact arithmetic, with a separate program that checks them, the evaluation that gave
the sorption budget, the programs that compare the statements of Section 2 of the article with direct
computation, and the program that writes the numbers read by the sources of the article and of the supplement
(counts, factors and descriptive values of the evaluations) from the result tables and the records. The proofs of the
article do not depend on any of these computations.


2. CONTENTS

specifications/
  specification_evaluation_N.txt      N = 1 to 4: English rendering of the rules of the specification of evaluation N,
                                      with the checksum of the specification, the checksum of the checksum list that
                                      contains it and the time at which this list was sealed
  timestamp_evaluation_N.ots          proof of the time stamp of that checksum list (OpenTimestamps format)

tables/
  table_evaluation_N.csv              result table of evaluation N, one line per record and arm; not every record
                                      occurs in every arm (Sections 7 and 8 below)

programs/
  evaluation_1.py                     evaluation 1: four-point criterion with the recorded displacements as abscissae
                                      (supplement, Section S4)
  evaluation_2.py                     evaluation 2: order of the retained samples; numerical verification of
                                      evaluation 1 (Sections S5, S8)
  evaluation_3.py                     evaluation 3: pair of triples under the force budget; exact polygons for the
                                      non-exclusions (Sections S6, S8)
  evaluation_4.py                     evaluation 4: order of all samples, separated samples, budget of evaluation 1,
                                      concave class, half of the envelope (Sections S5 to S8)
  controls_1.py                       control computations on artificial records for evaluation 1
  controls_2.py                       control computations on artificial records for evaluation 2
  controls_3.py                       control computations on artificial records for evaluation 3
  controls_4.py                       control computations on artificial records for evaluation 4
  check_polygons.py                   separate check of the stored polygons (Section S8)
  sorption_budget.py                  the evaluation that gave the sorption budget (Section S7)
  compare_tube_test.py                Section S9: the tube test of tube.py against linear programs
  compare_four_point.py               Section S9: distance formula and four-point criterion against linear programs
                                      and enumeration
  compare_three_quadruples.py         Section S9: the three quadruples of Lemma 3
  compare_order_decision.py           Section S9: decision on certificates from the order alone by three running
                                      extrema
  paper_numbers.py                    writes the numbers read by the sources of the article and of the supplement,
                                      from the four tables, the records and the two lists of tensile records
  tensile_records.py                  tensile records: reading of the workbook, hold, window, budgets (Section S1)
  tensile_record_list.txt             names of the tensile records that are evaluated (sheets of the workbook)
  tensile_records_not_evaluated.txt   the record sheets of the workbook that are not evaluated, each with the reason
  sorption_records.py                 sorption records: reading of the files, window, budget (Section S7)
  pair_of_triples.py                  rule and score of the pair of triples; the earlier examination (Section S2)
  tube.py                             tube test for one-switch functions in double precision
  four_point.py                       critical factor of the four-point criterion: ascent, and subsets with exchange
                                      for long records
  order.py                            factor from the order of the samples alone; exact tests of certificates
  separated.py                        factor from the order with separated samples; exact test
  concave.py                          exact test of the concave class
  polygon.py                          exact verification that a one-switch polygon lies within the budget
  non_exclusion.py                    construction of the polygons that are verified
  exact.py                            conversion of recorded numbers to fractions
  words.py                            the German words and column names of the tables with their English meaning
  common.py                           checksums of the inputs and of the tables, reading and writing of tables, logs

logs/
  log_NAME.txt                        log of the program NAME.py; 15 files

polygons/
  ARM__RECORD.json                    one file per verified polygon (603 files): arm, record, number of samples of the
                                      window, position of the switch sample (from 0), value there, vertices; the value
                                      and the coordinates of the vertices are fractions written as
                                      "numerator/denominator", whole numbers without a denominator

sorption_budget/
  sorption_budget_runs.csv            the runs of the stability study with their ranges (output of sorption_budget.py)

numbers/
  numbers.tex                         one macro per number, as read by the sources of the article and of the
                                      supplement
  numbers_origin.txt                  one line per number: name, value, origin (output of paper_numbers.py)


3. DATA

The programs read three openly archived data sets (references of the article).

  Tensile records    https://doi.org/10.5281/zenodo.18340365
                     archive Datenanhang_Excel.zip, file "A-Excel Dateien/A_1_Rohdaten_Gesamt.xlsx" (WORKBOOK below)
                     SHA-256 of the file: 6cb1b6a86838850588dcc7eb9fb5af3515b5dcd799abc999ba51f984e38e608a
  Sorption records   https://doi.org/10.2737/RDS-2025-0010
                     archive RDS-2025-0010.zip, folder Data with the files Lab*_*.csv (SORPTION_FOLDER below);
                     80 files are read
  Stability study    https://doi.org/10.2737/RDS-2024-0025
                     archive RDS-2024-0025.zip, folder Data with the files Lab*run*.csv (STABILITY_FOLDER below);
                     35 files are read

Each program that is started with WORKBOOK, SORPTION_FOLDER or STABILITY_FOLDER (Section 5) compares what it reads
there with the checksums in programs/common.py: the SHA-256 checksum of the workbook and, for each of the two folders,
one checksum formed from the names and the SHA-256 checksums of the files.

The workbook contains 263 record sheets (sheets whose name is a number). Evaluated are the 230 records named in
programs/tensile_record_list.txt, the records of the earlier examination (supplement, Sections S1 and S3).
The other 33 sheets are listed in programs/tensile_records_not_evaluated.txt with the reason: 24 belong to
specimens that the master sheet of the data set (A_4_Masterblatt.xlsx, column "Sortierklasse", entry "aussortiert")
lists as rejected in the visual strength grading, 6 to specimens without an entry in the master sheet, and 3 had
been set aside by a preceding curve-fit analysis of the same tests.


4. REQUIREMENTS

Python 3.12 or later with NumPy; compare_tube_test.py and compare_four_point.py also need SciPy. The logs in logs/
were produced with Python 3.12.3, NumPy 2.4.2 and SciPy 1.17.0 on Linux (x86-64).


5. HOW TO RUN

All programs are started from inside programs/. OUT stands for a folder that receives the tables, the logs and the
other output.

    python3 evaluation_1.py WORKBOOK SORPTION_FOLDER OUT
    python3 evaluation_2.py WORKBOOK OUT
    python3 evaluation_3.py WORKBOOK SORPTION_FOLDER OUT
    python3 evaluation_4.py WORKBOOK SORPTION_FOLDER OUT
    python3 check_polygons.py WORKBOOK SORPTION_FOLDER OUT
    python3 paper_numbers.py WORKBOOK OUT
    python3 sorption_budget.py STABILITY_FOLDER OUT
    python3 controls_1.py > OUT/log_controls_1.txt                       (likewise controls_2.py to controls_4.py)
    python3 compare_tube_test.py > OUT/log_compare_tube_test.txt         (likewise the other three compare_*.py)

The four evaluations are run in this order: evaluations 2 and 3 read the table of evaluation 1 from OUT, evaluation 3
also compares the table of evaluation 2 with its listed checksum, and evaluation 4 reads the tables of evaluations 1
to 3 and the folder OUT/polygons written by evaluation 3.
check_polygons.py reads OUT/polygons and the table of evaluation 3, paper_numbers.py reads the four tables and the two
lists of tensile records. The other programs do not depend on each other. The evaluations and check_polygons.py use
14 parallel processes; another number can be given as a last argument and does not change the results. Each of the
15 programs started in this way ends with the line "RESULT: PASS" if all of its checks hold; the other files of
programs/ with the ending .py are modules used by these programs. Random numbers in the control and comparison
programs come from generators with fixed seeds. Where the control and comparison programs compare floating-point
values with a tolerance, the tolerance is written in the program and not always in the check line.

Run times of the run that produced the logs (machine with 32 processor cores), in seconds:
    evaluation_1.py               406
    evaluation_2.py               293
    evaluation_3.py               48
    evaluation_4.py               143
    check_polygons.py             38
    compare_four_point.py         562
    compare_tube_test.py          24
    controls_1.py                 20
    every other program at most 8


6. WHAT THE RUNS REPRODUCE

Each evaluation program writes OUT/table_evaluation_N.csv and compares its SHA-256 checksum with the checksum of the
table in tables/, which is listed in programs/common.py (line "CHECK PASS table_evaluation_N.csv has the listed
checksum" of the log). The checksums are

    table_evaluation_1.csv   9cb8c606138787ecd3cff0855fa5d18e0113eff3907404444861cf26982ce69b
    table_evaluation_2.csv   c9700220e929818dbc81076dbd5b74ca4981b11e336488620d8748b45ca4faa0
    table_evaluation_3.csv   199e61110f3fa0fd2225ae8e24a95567f2fec6c54a6d78e0b51967e3ebbe6abb
    table_evaluation_4.csv   d115774bdb74af8197d9755fac629411fbab4923c6eb31eb660188887b22cbf7

evaluation_3.py also writes OUT/polygons, sorption_budget.py writes OUT/sorption_budget_runs.csv, and
paper_numbers.py writes OUT/numbers.tex and OUT/numbers_origin.txt.


7. ARMS OF THE EVALUATIONS

An arm is one variant of an evaluation; the column "arm" of a table names it.

  1  Z1                         tensile records, hold removed, budget with the secant slope (main variant)
  1  Z1s                        tensile records, hold removed, budget with the steepest chord slope
  1  Z1v                        tensile records as recorded (hold kept), budget with the secant slope
  1  Z2                         sorption records
  1  Z1+, Z2+                   controls: the windows of Z1 and Z2 with an added downward jump
  2  R1, R1h                    order of the retained samples under the force budget; h: hold removed
  2  R1+                        control: the windows of R1 with an added downward jump
  2  N:Z1, N:Z1s, N:Z1v         numerical verification of the three tensile arms of evaluation 1
  3  S6F                        pair of triples under the force budget, records as recorded
  3  X:Z1, X:Z1s, X:Z1v, X:Z2   exact polygons for the records not excluded in evaluation 1 (tensile arms: also those
                                left numerically open; X:Z2: only the verdict "not excluded")
  4  R1, R1h                    repetition of the two arms of evaluation 2
  4  U1, U1h                    order of all samples of the window
  4  T1, T1h                    order with separated samples
  4  E1, E1v                    order under the budget of evaluation 1; E1: hold removed, E1v: hold kept
  4  S6F, S6Fh                  pair of triples under the force budget; S6Fh: hold removed
  4  U1h+, T1h+                 controls with an added downward jump
  4  D                          differences of recorded displacement within the certificates of arm R1 of evaluation 2
  4  F:Z1v                      numerical follow-up for five records of arm Z1v
  4  Z2h                        sorption records: duration of the window, concave class, half of the envelope


8. WORDS OF THE TABLES

The tables were written with German column names and German words for verdicts and reasons. The programs write the
same words so that the tables can be compared byte by byte; programs/words.py is the only place where they occur.

Words:
  AUSGESCHLOSSEN                                            the class is excluded
  NICHT AUSGESCHLOSSEN                                      the class is not excluded
  NUMERISCH OFFEN                                           neither of the two was confirmed in double precision
  NICHT AUSWERTBAR                                          the record cannot be evaluated (see the column of reasons)
  ZERTIFIKAT FEHLT                                          factor above 1 without a confirmed quadruple (does not
                                                            occur)
  RECHENAUSNAHME                                            an exception was raised (does not occur)
  HALT                                                      a hold was found
  KEIN_HALT                                                 no hold was found
  UNGUELTIG_ZEIT                                            a sample has no number in the time column; no hold is
                                                            applied
  ZERTIFIZIERT AUSGESCHLOSSEN                               both inequalities hold beyond the bound (does not occur)
  KEIN AUSSCHLUSS ANGEZEIGT                                 no concave-convex order at the six samples
  UNENTSCHIEDEN                                             concave-convex order within the bound, or examination not
                                                            possible
  unter 100 Punkten                                         fewer than 100 samples
  Kraftschwelle nie erreicht                                2 percent of the maximum force never reached
  Fenster zu kurz oder unter 100 Punkten                    window of length zero or with fewer than 100 samples
  Spalten unvollstaendig oder unter 30 Punkten              the lines with time, humidity and temperature and those
                                                            with time and mass differ in number (for example, a column
                                                            is not available), or fewer than 30 samples
  unter 30 Punkten                                          fewer than 30 samples
  Ziel-Feuchte nie erreicht                                 target humidity minus 1 never reached
  Feuchteband nie erreicht                                  no sample within 2 of the target humidity
  Fensterlaenge null                                        window of duration zero or less
  unter 30 Punkten im Fenster                               fewer than 30 samples in the window
  Gueltigkeitsband verletzt (RH ..., Temp ...)              fewer than 95 percent of the samples within the humidity
                                                            band or within the temperature band
  OHNE EXAKTES ZERTIFIKAT                                   factor above 1, certificate not confirmed exactly
  KEIN AUSSCHLUSS AUS DER REIHENFOLGE                       evaluation 2: no exclusion from the order alone
  KEIN AUSSCHLUSS                                           evaluations 3 and 4: no exclusion by this test
  NACHWEIS                                                  evaluation 2: line of the numerical verification
  STUETZEN NICHT VERSCHIEDEN                                the six samples of the pair of triples are not distinct
  EXAKTER ZEUGE                                             a one-switch polygon within the budget was verified
                                                            exactly
  KEIN EXAKTER ZEUGE                                        no such polygon was found (does not occur)
  NACHSCHAU                                                 evaluation 4: line of the numerical follow-up
  BESCHREIBUNG                                              evaluation 4: descriptive line without a verdict
  OFFEN                                                     evaluation 4: neither excluded nor shown not excluded
  kein exakter Zeuge bei den drei Konstruktions-Faktoren    none of the three constructions
  Teilmenge bei 0,9*rho unmachbar                           no one-switch sequence on the subset at 0.9 rho
  keine neuen Punkte                                        the exchange adds no samples
  Rundengrenze                                              limit of rounds reached
  RECHENAUSNAHME ...                                        precedes the text of an exception
  konkave Majorante (exakt)                                 smallest concave majorant within the upper bounds
  Vier-Punkte-Zertifikat (exakt)                            quadruple of evaluation 1, verified exactly
  Ein-Wechsel-Zeuge (exakt, Konstruktions-Faktor ...)       one-switch polygon, verified exactly

Columns of table_evaluation_1.csv:
  arm                   arm of the evaluation
  reihe                 record: sheet of the workbook, or file name
  urteil                one of the verdicts above
  n                     number of samples evaluated
  unten                 computed critical factor; long records: its lower value
  oben                  long records: upper value of the critical factor, a floating-point value and not a certified
                        bound (see four_point.critical_factor_long); other records with a factor of at most 1: largest
                        ratio |y_i - s_i| / rho_i of the sequence y that tube.one_switch_sequence proposes for the
                        stated budget, or inf if it proposes none; otherwise as 'unten'
  kappa_q               factor K(q) of the returned quadruple, computed directly
  q                     returned quadruple (i, j, k, l): positions among the samples, from 0
  n_teil                long records: size of the last subset; otherwise as 'n'
  runden                steps of the ascent; long records: rounds of the exchange
  konvergiert           long records: the exchange ended with the upper value at most the tolerance above the lower
                        one, or, while the subset was still proper, with no sample above the factor of the
                        construction (see four_point.critical_factor_long); in this table always the former, which a
                        check line of evaluation 1 measures
  zeuge_ok              factor of at most 1: a sequence within the stated budget was found in double precision and
                        passed the numerical test of the one-switch form (largest ratio at most 1 + 1e-9,
                        tube.is_one_switch); long records: the upper value is at most 1
  kappa_stuetzen        score K_6 of the pair of triples under the budget of the arm
  kappa_vorgesehen      control arms: factor of the quadruple around the added jump
  sechs_punkte          outcome of the earlier examination with the pair of triples
  halt                  tensile records, arms with the hold removed: hold found or not
  F_max                 tensile records: maximum force of the window, kN
  L                     tensile records: span of displacement of the window, mm (arms Z1, Z1s: after the displacements
                        following the removed part were reduced by the displacement accumulated over it; arm Z1v: as
                        recorded)
  steigung              tensile records: slope S of the budget, kN/mm
  rho_min               smallest budget of a sample
  rho_max               largest budget of a sample
  ziel_ist              sorption records: median humidity of the second half of the record
  gestrichen            sorption records: samples removed because of equal time stamps
  grund                 reason, where a record cannot be evaluated

Columns of table_evaluation_2.csv:
  arm                   arm of the evaluation
  reihe                 record: sheet of the workbook
  urteil                one of the verdicts above
  n                     number of samples
  kappa                 arms R: factor from the order alone; arms N: critical factor recomputed
  q                     arms R: returned quadruple, positions among the samples from 0
  exakt                 the certificate holds in exact arithmetic (arms R: tested only if the factor exceeds 1,
                        otherwise False; arms N: that of evaluation 1)
  kappa_vorgesehen      control arm: factor of the quadruple around the added jump
  oben                  arms N: largest ratio |y_i - s_i| / rho_i of the sequence y that tube.one_switch_sequence
                        proposes for the budget enlarged slightly beyond the computed factor, or inf if it proposes
                        none
  zeuge_einwechsel      arms N: that sequence was found and passed the numerical test of the one-switch form
                        (tube.is_one_switch)
  schritte              arms N: steps of the ascent
  kappa_lauf1           arms N: factor in the table of evaluation 1
  urteil_lauf1          arms N: verdict in the table of evaluation 1
  F_max                 arms R: maximum force of the window, kN
  rho_min               arms R: smallest budget of a sample
  rho_max               arms R: largest budget of a sample
  grund                 reason, where a record cannot be evaluated

Columns of table_evaluation_3.csv:
  arm                   arm of the evaluation
  reihe                 record: sheet of the workbook, or file name
  urteil                one of the verdicts above
  n                     number of samples of the window
  faktor                arm S6F: score K_6 of the pair of triples
  exakt                 arm S6F: both inequalities hold exactly (only if K_6 > 1); arms X: polygon verified exactly
  q                     arm S6F: positions of the six samples among the samples, from 0
  faktor_konstruktion   arms X: factor of the tube used for the construction, at most 1 (1: the budget itself)
  ecken                 arms X: number of vertices of the polygon
  runden                arms X: rounds of the exchange
  n_teil                arms X: number of samples from which the nodes were taken
  grund                 reason, where no polygon was verified

Columns of table_evaluation_4.csv:
  arm                   arm of the evaluation
  reihe                 record: sheet of the workbook, or file name
  urteil                one of the verdicts above
  n                     number of samples evaluated
  kappa                 factor from the order; arms S6F, S6Fh: score K_6; arm F:Z1v: critical factor
  q                     returned quadruple; arms S6F, S6Fh: the six samples
  exakt                 arms R1, R1h, U1, U1h, T1, T1h, E1, E1v and the control arms: the certificate holds in exact
                        arithmetic (tested only if the factor exceeds 1, otherwise False); arms S6F, S6Fh: both
                        inequalities hold exactly (tested only if K_6 > 1, otherwise empty); arms D, F:Z1v, Z2h: empty
  kappa_vorgesehen      control arms: factor of the quadruple around the added jump
  n_alle                all samples between the first and the last retained sample of the window
  n_beh                 retained samples of the window
  F_max                 arms R1, R1h: maximum force of the window, kN
  steigung              arms E1, E1v: secant slope of the window, kN/mm
  dw_ij                 arm D: difference of recorded displacement from i to j, mm
  dw_jk                 arm D: the same from j to k
  dw_kl                 arm D: the same from k to l
  schritte              arm F:Z1v: steps of the ascent
  eps_gleit             arm F:Z1v: smallest tested relative enlargement with a sequence in double precision
  eps_exakt             arm F:Z1v: smallest tested relative enlargement with an exactly verified polygon
  dw_min                arm F:Z1v: smallest step of recorded displacement, mm
  dw_unter_1e6          arm F:Z1v: number of steps below 1e-6 mm
  urteil_lauf1          arm F:Z1v: verdict in the table of evaluation 1
  zeuge_lauf2           arm F:Z1v: column 'zeuge_einwechsel' of the table of evaluation 2
  dauer_h               arm Z2h: duration of the window, hours
  schritt_median_min    arm Z2h: median sampling step, minutes
  rho                   arm Z2h: budget, mg
  rho_halb              arm Z2h: half-width with half the envelope, mg
  konkav                arm Z2h: a concave function passes under the budget
  konkav_beleg          arm Z2h: where not, the reported triple is forced convex exactly
  konkav_halb           arm Z2h: a concave function passes with half the envelope
  konkav_halb_beleg     arm Z2h: where not, the reported triple is forced convex exactly
  kappa_lauf1           arm Z2h: factor in the table of evaluation 1
  kappa_halb            arm Z2h: factor of evaluation 1 converted to half the envelope
  beleg                 arm Z2h: kind of evidence for the verdict with half the envelope
  m_zeuge               arm Z2h: switch sample of the polygon verified with half the envelope
  m_lauf3               arm Z2h: switch sample of the polygon of evaluation 3
  n_lauf1               arm Z2h: number of samples in the table of evaluation 1
  grund                 reason, where a record cannot be evaluated

Entries True and False are truth values; an empty entry means that the column does not apply to the line.


9. SPECIFICATIONS AND PROGRAMS OF THE ORIGINAL RUNS

Each evaluation was specified in writing before it was run. The specifications are written in German; the folder
specifications/ contains an English rendering of their rules. Each rendering states the checksum of the specification
and the checksum of the checksum list of which it is the first entry; the time stamp was taken of this list, and the
file timestamp_evaluation_N.ots is its proof. The checksum lists themselves are not among the files. The tables in
tables/ were computed with the programs named in the checksum lists of the specifications. The programs in programs/
were written afterwards with English names and texts: the modules tube.py, four_point.py, order.py, separated.py,
concave.py and polygon.py and the control and comparison programs carry over the original code with changed names,
texts and import lines (controls_4.py compares the window with a second computation contained in that program), the
other programs were written anew. Each evaluation program reproduces its table byte by byte. The earlier examination is
reproduced by the rule of the original program: the six samples are taken among all retained samples of a tensile
record and among all samples of a sorption record.

The lines of the logs that begin with CHECK record the checks made by the programs in programs/: the checksums of the
measured data and of the tables, the counts of the earlier examination, the certificates of the verdicts, the controls
with added jumps, the tolerance reached for the long records and the consistency conditions between the evaluations.
They stand for the gates listed in the specifications, with the following differences and one addition (long records).

Inputs (gates T0, G0, H0, P0). The original runs compared the checksums of six files: the workbook, the program and
the result table of the earlier examination, the program and the overview of the hold, and a table of data of the
specimens; from evaluation 2 on also the seals of the preceding evaluations. The evaluation programs here compare the
checksums of the measured data they read (Section 3: the workbook; in evaluations 1, 3 and 4 also the checksum formed
from the sorption files) and, in place of the seals, the checksums of the tables of the preceding evaluations. The list
of the tensile records in programs/ is read as it is. So are the polygon files written by evaluation 3, from which
evaluation 4 takes the switch sample of a sorption record; check_polygons.py verifies every polygon file together with
its switch sample.

Gate T2. The comparison of the sorption windows with the stored table of the earlier examination is not repeated,
because that table is not among the files.

Gate T4. The check line concerns the verdicts "excluded" and "not excluded". A numerically open verdict carries no
certificate, and the records that cannot be evaluated are not part of the check.

Gate T6. The specification names the six samples of the earlier examination. The original run and evaluation_1.py
compute the score on the six samples taken within the window; the earlier examination took them among all retained
samples of the record, also those before the window. A check line of evaluation_1.py compares the two selections in
every window of the tensile records, with the hold kept and with the hold removed: they give the same six samples in
all 460 windows, so that for these records the comparison made is the comparison specified. For a record on which
the two selections differed it would not be. The scores of the arms S6F and S6Fh (evaluations 3 and 4) are likewise
computed on the six samples taken within the window.

Long records (addition). The specification of evaluation 1 describes the exchange "until the two bounds differ by at
most 10^-6 relative or 10^-4 absolute (at most 60 rounds)". four_point.critical_factor_long also ends, while the subset
is still proper, when no sample lies above the factor of its construction; the two values can then differ by more than
this tolerance, and if that factor or a ratio is not finite, the upper value can be nan (not a number). The column
"konvergiert" is set in both cases (article, Section 3.4). The upper value is a floating-point value
and not a certified bound. A check line of evaluation_1.py therefore measures the difference itself: in each of the
154 computed long records (arms Z2 and Z2+) the upper value is not below the lower one and at most the tolerance
above it, and fewer than 60 rounds were needed. A second check line shows on an artificial record that the flag alone
does not imply the tolerance.

Gate P2a. The original run compared the windows of two programs. Here each window that is formed is compared with a
second, direct computation in evaluation_4.py, and its number of retained samples with the table of evaluation 2. A
window is formed for each of the 230 records, with the hold kept and with the hold removed (460 windows).

Gate P2b. As in the original run, the verdicts of evaluation 2 are compared by whether they are exclusions; the other
verdicts are worded differently in the tables of evaluations 2 and 4.

The specifications, their checksum lists and the programs named there are available from the author on request.
