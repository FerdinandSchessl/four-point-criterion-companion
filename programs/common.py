"""Shared helpers of the evaluation programs: input files, lists of the tensile records, tables and logs."""
import csv
import glob
import hashlib
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))

# Checksums of the input files for which the result tables were computed: the workbook of the tensile records, and one
# checksum each for the sorption records and for the runs of the stability study (see sorption_digest).
WORKBOOK_SHA256 = '6cb1b6a86838850588dcc7eb9fb5af3515b5dcd799abc999ba51f984e38e608a'
SORPTION_SHA256 = '5bb1de3ca78d9e9041ec6fd7df7da8635a007af29665a201c7cca1612cf4994d'
STABILITY_SHA256 = '43d9a16eb009bd9b8643fb1bc48b0ca8e0534a032d34e926bb9be8bbb3be535c'

SORPTION_FILE = re.compile(r'Lab([A-Z]+)_(\d+)_(\d+)\.csv$')

# Checksums of the four result tables that the evaluation programs reproduce.
TABLE_SHA256 = {
    1: '9cb8c606138787ecd3cff0855fa5d18e0113eff3907404444861cf26982ce69b',
    2: 'c9700220e929818dbc81076dbd5b74ca4981b11e336488620d8748b45ca4faa0',
    3: '199e61110f3fa0fd2225ae8e24a95567f2fec6c54a6d78e0b51967e3ebbe6abb',
    4: 'd115774bdb74af8197d9755fac629411fbab4923c6eb31eb660188887b22cbf7',
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def tensile_record_names():
    """Names of the tensile records that are evaluated (sheets of the workbook), from tensile_record_list.txt."""
    with open(os.path.join(HERE, 'tensile_record_list.txt'), encoding='utf-8') as fh:
        return [line.strip() for line in fh if line.strip()]


def tensile_records_not_evaluated():
    """The record sheets of the workbook that are not evaluated, as pairs (name, reason), from
    tensile_records_not_evaluated.txt (one line per sheet: name, tabulator, reason)."""
    with open(os.path.join(HERE, 'tensile_records_not_evaluated.txt'), encoding='utf-8') as fh:
        return [tuple(line.rstrip('\n').split('\t')) for line in fh if line.strip()]


def sorption_files(folder):
    """Paths of the sorption records in the folder, sorted by name."""
    paths = sorted(glob.glob(os.path.join(folder, 'Lab*_*.csv')))
    return [p for p in paths if SORPTION_FILE.search(os.path.basename(p))]


def sorption_digest(paths):
    """One checksum for the sorption records: SHA-256 over the names and the SHA-256 checksums of the files."""
    h = hashlib.sha256()
    for path in paths:
        h.update((os.path.basename(path) + ' ' + sha256(path) + '\n').encode('utf-8'))
    return h.hexdigest()


def table_path(folder, number):
    return os.path.join(folder, f'table_evaluation_{number}.csv')


def check_inputs(log, workbook_path, sorption_paths):
    log.check(sha256(workbook_path) == WORKBOOK_SHA256, 'checksum of the workbook as listed')
    log.check(sorption_digest(sorption_paths) == SORPTION_SHA256,
              f'checksum of the {len(sorption_paths)} sorption files as listed')


def check_table(log, folder, number):
    """Check line: the table of the evaluation in the folder has the listed checksum."""
    log.check(sha256(table_path(folder, number)) == TABLE_SHA256[number],
              f'table_evaluation_{number}.csv has the listed checksum')


def write_table(path, columns, rows):
    """Writes rows (dicts with the names used in the programs) under the column names of the table."""
    with open(path, 'w', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=[column for _, column in columns])
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(name, '') for name, column in columns})


def read_table(path, columns):
    """Reads a table; returns a list of dicts with the names used in the programs (all values as text)."""
    name_of = {column: name for name, column in columns}
    with open(path, newline='') as fh:
        return [{name_of[column]: value for column, value in row.items()} for row in csv.DictReader(fh)]


def median_count(values):
    """Median of counts (whole numbers that are not negative) as it is printed: the whole number, or the number
    ending in .5 that lies halfway between the two middle values."""
    ordered = sorted(int(value) for value in values)
    if ordered[0] < 0:
        raise ValueError('median_count is written for counts; a negative number was given')
    low, high = ordered[(len(ordered) - 1) // 2], ordered[len(ordered) // 2]
    return (low + high) // 2 if (low + high) % 2 == 0 else f'{(low + high) // 2}.5'


class Log:
    """Lines go to the screen and to a file; check() records whether a check passed."""

    def __init__(self, path):
        self.file = open(path, 'w', encoding='utf-8')
        self.passed = True

    def say(self, *parts):
        text = ' '.join(str(part) for part in parts)
        print(text, flush=True)
        self.file.write(text + '\n')
        self.file.flush()

    def check(self, passed, text):
        self.passed = self.passed and bool(passed)
        self.say('CHECK', 'PASS' if passed else 'FAIL', text)

    def close(self):
        self.say('RESULT:', 'PASS' if self.passed else 'FAIL')
        self.file.close()
        return 0 if self.passed else 1
