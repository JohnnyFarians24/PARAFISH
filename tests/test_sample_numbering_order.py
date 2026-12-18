"""Sample ids do not depend on the order the files were uploaded (plan task 0.5).

The _01/_02 suffix comes from one counter across every sample group, and the groups were
numbered in upload order: uploading APTL64F before APTL64B gave aptl64f_18s_01 and
aptl64b_18s_02, the alphabetical upload the reverse. In the October 18S runs the same
specimen therefore had a different id from one run to the next.
"""

from __future__ import annotations

import itertools
import unittest

from ui.callbacks_samples import parse_sample_names

FILES = [
    "APTL64B_18S_R1.fastq.gz",
    "APTL64B_18S_R2.fastq.gz",
    "APTL64F_18S_R1.fastq.gz",
    "APTL64F_18S_R2.fastq.gz",
    "APTL70_COI.extendedFrags.fastq",
]


def _ids(filenames):
    return {sample["r1"]: sample["internal_id"] for sample in parse_sample_names(list(filenames))}


class UploadOrderTests(unittest.TestCase):
    def test_every_upload_order_gives_the_same_ids(self):
        expected = _ids(sorted(FILES))
        for order in itertools.permutations(FILES):
            with self.subTest(order=order):
                self.assertEqual(_ids(order), expected)

    def test_numbers_follow_the_alphabetical_order_of_the_files(self):
        ids = _ids(reversed(FILES))
        self.assertTrue(ids["APTL64B_18S_R1.fastq.gz"].endswith("_01"))
        self.assertTrue(ids["APTL64F_18S_R1.fastq.gz"].endswith("_02"))

    def test_mates_stay_paired_in_any_order(self):
        for sample in parse_sample_names(list(reversed(FILES))):
            if sample["mode"] == "PE":
                self.assertEqual(sample["r1"].replace("_R1", "_R2"), sample["r2"])


if __name__ == "__main__":
    unittest.main()
