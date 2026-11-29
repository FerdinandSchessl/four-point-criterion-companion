"""Words of the result tables.

The result tables were written with German column names and German words for verdicts and reasons. The programs of this
folder reproduce the tables byte by byte and therefore write the same words. This module is the only place where they
occur; the English meaning stands beside each word, and the programs use the English names.
"""

# ---- verdicts of the evaluations
EXCLUDED = 'AUSGESCHLOSSEN'                    # the class is excluded
NOT_EXCLUDED = 'NICHT AUSGESCHLOSSEN'          # the class is not excluded
NUMERICALLY_OPEN = 'NUMERISCH OFFEN'           # neither of the two was confirmed in double precision
NOT_EVALUABLE = 'NICHT AUSWERTBAR'             # the record cannot be evaluated (see the column of reasons)
CERTIFICATE_MISSING = 'ZERTIFIKAT FEHLT'       # factor above 1 without a confirmed quadruple (does not occur)
COMPUTATION_ERROR = 'RECHENAUSNAHME'           # an exception was raised (does not occur)

# ---- hold of the tensile records
HOLD_FOUND = 'HALT'                            # a hold was found
HOLD_NONE = 'KEIN_HALT'                        # no hold was found
HOLD_NO_TIME = 'UNGUELTIG_ZEIT'                # a sample has no number in the time column; no hold is applied

# ---- outcomes of the earlier examination with the pair of triples
EARLIER_EXCLUDED = 'ZERTIFIZIERT AUSGESCHLOSSEN'   # both inequalities hold beyond the bound (does not occur)
EARLIER_NO_ORDER = 'KEIN AUSSCHLUSS ANGEZEIGT'     # no concave-convex order at the six samples
EARLIER_WITHIN_BOUND = 'UNENTSCHIEDEN'             # concave-convex order within the bound, or examination not possible

# ---- reasons: tensile records
UNDER_100_SAMPLES = 'unter 100 Punkten'                            # fewer than 100 samples
THRESHOLD_NOT_REACHED = 'Kraftschwelle nie erreicht'               # 2 percent of the maximum force never reached
WINDOW_TOO_SHORT = 'Fenster zu kurz oder unter 100 Punkten'        # window of length zero or with fewer than 100 samples

# ---- reasons: sorption records
COLUMNS_INCOMPLETE = 'Spalten unvollstaendig oder unter 30 Punkten'   # the lines with time, humidity and temperature
#                                                                       and those with time and mass differ in number
#                                                                       (for example, a column is not available), or
#                                                                       fewer than 30 samples
UNDER_30_SAMPLES = 'unter 30 Punkten'                                 # fewer than 30 samples
TARGET_NOT_REACHED = 'Ziel-Feuchte nie erreicht'                      # target humidity minus 1 never reached
BAND_NOT_REACHED = 'Feuchteband nie erreicht'                         # no sample within 2 of the target humidity
WINDOW_LENGTH_ZERO = 'Fensterlaenge null'                             # window of duration zero or less
UNDER_30_IN_WINDOW = 'unter 30 Punkten im Fenster'                    # fewer than 30 samples in the window
VALIDITY_BAND = 'Gueltigkeitsband verletzt (RH {:.2f}, Temp {:.2f})'  # fewer than 95 percent of the samples within the
#                                                                       humidity band or within the temperature band

# ---- columns of the table of evaluation 1: (name used in the programs, column name in the table)
COLUMNS_1 = (
    ('arm', 'arm'),                          # arm of the evaluation
    ('record', 'reihe'),                     # record: sheet of the workbook, or file name
    ('verdict', 'urteil'),                   # one of the verdicts above
    ('n', 'n'),                              # number of samples evaluated
    ('lower', 'unten'),                      # computed critical factor; long records: its lower value
    ('upper', 'oben'),                       # long records: upper value of the critical factor, a floating-point value
    #                                          and not a certified bound (see four_point.critical_factor_long); other
    #                                          records with a factor of at most 1: largest ratio |y_i - s_i| / rho_i of
    #                                          the sequence y that tube.one_switch_sequence proposes for the stated
    #                                          budget, or inf if it proposes none; otherwise as 'unten'
    ('factor_quadruple', 'kappa_q'),         # factor K(q) of the returned quadruple, computed directly
    ('quadruple', 'q'),                      # returned quadruple (i, j, k, l): positions among the samples, from 0
    ('n_subset', 'n_teil'),                  # long records: size of the last subset; otherwise as 'n'
    ('rounds', 'runden'),                    # steps of the ascent; long records: rounds of the exchange
    ('converged', 'konvergiert'),            # long records: the exchange ended with the upper value at most the
    #                                          tolerance above the lower one, or, while the subset was still proper,
    #                                          with no sample above the factor of the construction (see
    #                                          four_point.critical_factor_long); in this table always the former, which
    #                                          a check line of evaluation 1 measures
    ('sequence_verified', 'zeuge_ok'),       # factor of at most 1: a sequence within the stated budget was found in
    #                                          double precision and passed the numerical test of the one-switch form
    #                                          (largest ratio at most 1 + 1e-9, tube.is_one_switch); long records: the
    #                                          upper value is at most 1
    ('pair_score', 'kappa_stuetzen'),        # score K_6 of the pair of triples under the budget of the arm
    ('planned_factor', 'kappa_vorgesehen'),  # control arms: factor of the quadruple around the added jump
    ('earlier_outcome', 'sechs_punkte'),     # outcome of the earlier examination with the pair of triples
    ('hold', 'halt'),                        # tensile records, arms with the hold removed: hold found or not
    ('F_max', 'F_max'),                      # tensile records: maximum force of the window, kN
    ('L', 'L'),                              # tensile records: span of displacement of the window, mm (arms Z1, Z1s:
    #                                          after the displacements following the removed part were reduced by the
    #                                          displacement accumulated over it; arm Z1v: as recorded)
    ('slope', 'steigung'),                   # tensile records: slope S of the budget, kN/mm
    ('budget_min', 'rho_min'),               # smallest budget of a sample
    ('budget_max', 'rho_max'),               # largest budget of a sample
    ('target_humidity', 'ziel_ist'),         # sorption records: median humidity of the second half of the record
    ('removed', 'gestrichen'),               # sorption records: samples removed because of equal time stamps
    ('reason', 'grund'),                     # reason, where a record cannot be evaluated
)

# ---- further verdicts (evaluations 2 to 4)
NO_EXACT_CERTIFICATE = 'OHNE EXAKTES ZERTIFIKAT'               # factor above 1, certificate not confirmed exactly
NO_EXCLUSION_FROM_ORDER = 'KEIN AUSSCHLUSS AUS DER REIHENFOLGE'   # evaluation 2: no exclusion from the order alone
NO_EXCLUSION = 'KEIN AUSSCHLUSS'                               # evaluations 3 and 4: no exclusion by this test
VERIFICATION = 'NACHWEIS'                                      # evaluation 2: line of the numerical verification
PAIR_NOT_DISTINCT = 'STUETZEN NICHT VERSCHIEDEN'               # the six samples of the pair of triples are not distinct
EXACT_POLYGON = 'EXAKTER ZEUGE'                                # a one-switch polygon within the budget was verified exactly
NO_EXACT_POLYGON = 'KEIN EXAKTER ZEUGE'                        # no such polygon was found (does not occur)
FOLLOW_UP = 'NACHSCHAU'                                        # evaluation 4: line of the numerical follow-up
DESCRIPTION = 'BESCHREIBUNG'                                   # evaluation 4: descriptive line without a verdict
OPEN = 'OFFEN'                                                 # evaluation 4: neither excluded nor shown not excluded

# ---- reasons and kinds of evidence (evaluations 3 and 4)
NO_POLYGON_THREE_FACTORS = 'kein exakter Zeuge bei den drei Konstruktions-Faktoren'   # none of the three constructions
SUBSET_INFEASIBLE = 'Teilmenge bei 0,9*rho unmachbar'          # no one-switch sequence on the subset at 0.9 rho
NO_NEW_SAMPLES = 'keine neuen Punkte'                          # the exchange adds no samples
ROUND_LIMIT = 'Rundengrenze'                                   # limit of rounds reached
ERROR_PREFIX = 'RECHENAUSNAHME '                               # precedes the text of an exception
BY_CONCAVE_MAJORANT = 'konkave Majorante (exakt)'              # smallest concave majorant within the upper bounds
BY_QUADRUPLE = 'Vier-Punkte-Zertifikat (exakt)'                # quadruple of evaluation 1, verified exactly
BY_POLYGON = 'Ein-Wechsel-Zeuge (exakt, Konstruktions-Faktor {})'   # one-switch polygon, verified exactly

# ---- columns of the table of evaluation 2
COLUMNS_2 = (
    ('arm', 'arm'),                          # arm of the evaluation
    ('record', 'reihe'),                     # record: sheet of the workbook
    ('verdict', 'urteil'),                   # one of the verdicts above
    ('n', 'n'),                              # number of samples
    ('factor', 'kappa'),                     # arms R: factor from the order alone; arms N: critical factor recomputed
    ('quadruple', 'q'),                      # arms R: returned quadruple, positions among the samples from 0
    ('exact', 'exakt'),                      # the certificate holds in exact arithmetic (arms R: tested only if the
    #                                          factor exceeds 1, otherwise False; arms N: that of evaluation 1)
    ('planned_factor', 'kappa_vorgesehen'),  # control arm: factor of the quadruple around the added jump
    ('upper', 'oben'),                       # arms N: largest ratio |y_i - s_i| / rho_i of the sequence y that
    #                                          tube.one_switch_sequence proposes for the budget enlarged slightly beyond
    #                                          the computed factor, or inf if it proposes none
    ('sequence_one_switch', 'zeuge_einwechsel'),   # arms N: that sequence was found and passed the numerical test of
    #                                                the one-switch form (tube.is_one_switch)
    ('steps', 'schritte'),                   # arms N: steps of the ascent
    ('factor_evaluation_1', 'kappa_lauf1'),  # arms N: factor in the table of evaluation 1
    ('verdict_evaluation_1', 'urteil_lauf1'),   # arms N: verdict in the table of evaluation 1
    ('F_max', 'F_max'),                      # arms R: maximum force of the window, kN
    ('budget_min', 'rho_min'),               # arms R: smallest budget of a sample
    ('budget_max', 'rho_max'),               # arms R: largest budget of a sample
    ('reason', 'grund'),                     # reason, where a record cannot be evaluated
)

# ---- columns of the table of evaluation 3
COLUMNS_3 = (
    ('arm', 'arm'),                          # arm of the evaluation
    ('record', 'reihe'),                     # record: sheet of the workbook, or file name
    ('verdict', 'urteil'),                   # one of the verdicts above
    ('n', 'n'),                              # number of samples of the window
    ('score', 'faktor'),                     # arm S6F: score K_6 of the pair of triples
    ('exact', 'exakt'),                      # arm S6F: both inequalities hold exactly (only if K_6 > 1); arms X: polygon
    #                                          verified exactly
    ('positions', 'q'),                      # arm S6F: positions of the six samples among the samples, from 0
    ('construction_factor', 'faktor_konstruktion'),   # arms X: factor of the tube used for the construction, at most 1
    #                                                   (1: the budget itself)
    ('vertices', 'ecken'),                   # arms X: number of vertices of the polygon
    ('rounds', 'runden'),                    # arms X: rounds of the exchange
    ('n_subset', 'n_teil'),                  # arms X: number of samples from which the nodes were taken
    ('reason', 'grund'),                     # reason, where no polygon was verified
)

# ---- columns of the table of evaluation 4
COLUMNS_4 = (
    ('arm', 'arm'),                          # arm of the evaluation
    ('record', 'reihe'),                     # record: sheet of the workbook, or file name
    ('verdict', 'urteil'),                   # one of the verdicts above
    ('n', 'n'),                              # number of samples evaluated
    ('factor', 'kappa'),                     # factor from the order; arms S6F, S6Fh: score K_6; arm F:Z1v: critical factor
    ('quadruple', 'q'),                      # returned quadruple; arms S6F, S6Fh: the six samples
    ('exact', 'exakt'),                      # arms R1, R1h, U1, U1h, T1, T1h, E1, E1v and the control arms: the
    #                                          certificate holds in exact arithmetic (tested only if the factor exceeds
    #                                          1, otherwise False); arms S6F, S6Fh: both inequalities hold exactly
    #                                          (tested only if K_6 > 1, otherwise empty); arms D, F:Z1v, Z2h: empty
    ('planned_factor', 'kappa_vorgesehen'),  # control arms: factor of the quadruple around the added jump
    ('n_all', 'n_alle'),                     # all samples between the first and the last retained sample of the window
    ('n_retained', 'n_beh'),                 # retained samples of the window
    ('F_max', 'F_max'),                      # arms R1, R1h: maximum force of the window, kN
    ('slope', 'steigung'),                   # arms E1, E1v: secant slope of the window, kN/mm
    ('dw_ij', 'dw_ij'),                      # arm D: difference of recorded displacement from i to j, mm
    ('dw_jk', 'dw_jk'),                      # arm D: the same from j to k
    ('dw_kl', 'dw_kl'),                      # arm D: the same from k to l
    ('steps', 'schritte'),                   # arm F:Z1v: steps of the ascent
    ('eps_float', 'eps_gleit'),              # arm F:Z1v: smallest tested relative enlargement with a sequence in double precision
    ('eps_exact', 'eps_exakt'),              # arm F:Z1v: smallest tested relative enlargement with an exactly verified polygon
    ('dw_min', 'dw_min'),                    # arm F:Z1v: smallest step of recorded displacement, mm
    ('dw_below_1e6', 'dw_unter_1e6'),        # arm F:Z1v: number of steps below 1e-6 mm
    ('verdict_evaluation_1', 'urteil_lauf1'),   # arm F:Z1v: verdict in the table of evaluation 1
    ('sequence_evaluation_2', 'zeuge_lauf2'),   # arm F:Z1v: column 'zeuge_einwechsel' of the table of evaluation 2
    ('duration_h', 'dauer_h'),               # arm Z2h: duration of the window, hours
    ('median_step_min', 'schritt_median_min'),   # arm Z2h: median sampling step, minutes
    ('budget', 'rho'),                       # arm Z2h: budget, mg
    ('budget_half', 'rho_halb'),             # arm Z2h: half-width with half the envelope, mg
    ('concave', 'konkav'),                   # arm Z2h: a concave function passes under the budget
    ('concave_confirmed', 'konkav_beleg'),   # arm Z2h: where not, the reported triple is forced convex exactly
    ('concave_half', 'konkav_halb'),         # arm Z2h: a concave function passes with half the envelope
    ('concave_half_confirmed', 'konkav_halb_beleg'),   # arm Z2h: where not, the reported triple is forced convex exactly
    ('factor_evaluation_1', 'kappa_lauf1'),  # arm Z2h: factor in the table of evaluation 1
    ('factor_half', 'kappa_halb'),           # arm Z2h: factor of evaluation 1 converted to half the envelope
    ('evidence', 'beleg'),                   # arm Z2h: kind of evidence for the verdict with half the envelope
    ('switch_index', 'm_zeuge'),             # arm Z2h: switch sample of the polygon verified with half the envelope
    ('switch_index_evaluation_3', 'm_lauf3'),   # arm Z2h: switch sample of the polygon of evaluation 3
    ('n_evaluation_1', 'n_lauf1'),           # arm Z2h: number of samples in the table of evaluation 1
    ('reason', 'grund'),                     # reason, where a record cannot be evaluated
)
