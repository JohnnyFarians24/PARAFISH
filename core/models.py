"""Core contracts shared by every stage in the PARAFISH pipeline."""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from typing import Dict, List, Optional

from core.config import MIN_UNIQUE_SIZE


class AnalysisMode(Enum):
	"""Library layout for input FASTQ files."""

	SE = "SE"
	PE = "PE"


class AnalysisBranch(Enum):
	"""Separated analysis branches."""

	VSEARCH = "vsearch"
	DADA2 = "dada2"


class PhyloMode(Enum):
	"""Phylogenetic routing modes."""

	FAST = "fasttree"
	ROBUST = "raxml"
	HYBRID = "hybrid"


class Marker(Enum):
	"""Marker families used for downstream routing and references."""

	COI = "COI"
	ITS = "ITS"
	SSU_18S = "18S"
	LSU_28S = "28S"
	# Plan 2.7: the mitochondrial genes fish surveys use. "16S" here is the mitochondrial one
	# (a large-subunit rRNA), not the bacterial 16S that SILVA's SSU release holds.
	MT_12S = "12S"
	MT_16S = "16S"
	OTHER = "OTHER"


@dataclass
class SamplePaths:
	"""Paths to a sample's FASTQ files."""

	r1: Path
	r2: Optional[Path] = None

	def validate(self, mode: AnalysisMode):
		"""Validate that the requested layout exists on disk."""
		assert self.r1.exists(), f"R1 not found: {self.r1}"
		if mode == AnalysisMode.PE:
			assert self.r2 is not None, "Modo PE requer R2"
			assert self.r2.exists(), f"R2 not found: {self.r2}"


# Plan 1.7: what a sample is. Negative controls (the blanks) expose reagent and cross
# contamination and are the reference decontam scores features against; a positive
# control (a mock community or a spike) shows what the run can detect. Every control is
# kept out of diversity, prevalence and the grouped comparisons; only the negative ones
# enter the contamination screen. "negative_control" is a blank of unstated kind, which is
# also what a run saved before sample types (a ticked "Control" box) becomes.
SAMPLE = "sample"
FIELD_BLANK = "field_blank"
EXTRACTION_BLANK = "extraction_blank"
PCR_BLANK = "pcr_blank"
NEGATIVE_CONTROL = "negative_control"
POSITIVE_CONTROL = "positive_control"
SAMPLE_TYPES = (SAMPLE, FIELD_BLANK, EXTRACTION_BLANK, PCR_BLANK, NEGATIVE_CONTROL, POSITIVE_CONTROL)
NEGATIVE_TYPES = frozenset({FIELD_BLANK, EXTRACTION_BLANK, PCR_BLANK, NEGATIVE_CONTROL})
SAMPLE_TYPE_LABELS = {
	SAMPLE: "Sample",
	FIELD_BLANK: "Field / filtration blank",
	EXTRACTION_BLANK: "Extraction blank",
	PCR_BLANK: "PCR blank",
	NEGATIVE_CONTROL: "Other negative control",
	POSITIVE_CONTROL: "Positive control",
}


def sample_type_of(sample_type=None, is_control=False) -> str:
	"""The sample type to use: a known type as given, otherwise derived from the old control flag."""
	text = str(sample_type or "").strip().lower().replace(" ", "_").replace("-", "_")
	if text in SAMPLE_TYPES and not (text == SAMPLE and is_control):
		return text
	return NEGATIVE_CONTROL if is_control else SAMPLE


def is_negative_type(sample_type) -> bool:
	return sample_type in NEGATIVE_TYPES


@dataclass
class Sample:
	"""A single sample."""

	internal_id: str
	display_label: str
	paths: SamplePaths
	mode: AnalysisMode
	marker: Marker
	selected: bool = True
	# Negative/blank controls are sequenced alongside real samples to expose reagent
	# and cross-contamination. They must never be pooled into diversity statistics;
	# they are the reference against which contaminant features are called.
	is_control: bool = False
	# Free-form experimental group (site, host species, treatment...). Drives the
	# grouped comparisons (PERMANOVA, ordination ellipses). None = ungrouped.
	group: Optional[str] = None
	# Plan 1.6: the host species the sample was taken from (e.g. "Gadus morhua"). Features
	# whose consensus falls in it are marked as host and set apart from parasite reports.
	host: Optional[str] = None
	# Plan 1.7: one of SAMPLE_TYPES. ``is_control`` stays the "not a biological sample"
	# flag the rest of the code reads, and follows the type.
	sample_type: str = SAMPLE
	# Plan 5.2: what the sample sheet says besides the host and the type: tissue,
	# individual, site, date, and any other column (Season...), as text by column.
	metadata: Dict[str, str] = field(default_factory=dict)

	def __post_init__(self):
		self.sample_type = sample_type_of(self.sample_type, self.is_control)
		self.is_control = self.sample_type != SAMPLE

	@property
	def is_negative_control(self) -> bool:
		return is_negative_type(self.sample_type)


def control_sample_ids(samples) -> List[str]:
	"""Every control, negative or positive: kept out of diversity and prevalence."""
	return [sample.internal_id for sample in samples if sample.is_control]


def negative_control_ids(samples) -> List[str]:
	"""The blanks: the reference of the contamination screen."""
	return [sample.internal_id for sample in samples if sample.is_negative_control]


@dataclass
class StepOutput:
	"""The standard return shape of a pipeline step."""

	step_name: str
	success: bool
	files: Dict[str, Path]
	log: Optional[Path] = None
	metrics: Dict[str, float] = field(default_factory=dict)
	error_message: Optional[str] = None
	# Plan 3.6: where a remote search's answers came from, when some were kept ones.
	origin: str = ""


@dataclass
class RunConfig:
	"""The complete configuration of a run."""

	run_id: str
	samples: List[Sample]
	branch: AnalysisBranch
	analysis_method: str = "vsearch"
	# The run's marker, resolved once from the primer preset (falling back to the
	# sample file names) and carried here so every stage answers "what was amplified"
	# the same way. Derived per-caller before this existed, which is how the Databases
	# stage came to believe a COI/Leray run was OTHER.
	marker: str = ""
	enabled_stages: Dict = field(default_factory=dict)
	phylo_mode: Optional[PhyloMode] = None
	output_dir: Path = Path("./output")
	# The merge step's parameters, whatever the merger (plan 2.1: VSEARCH by default, PEAR
	# only on request: its licence forbids commercial use).
	pear_params: Dict = field(default_factory=lambda: {
		"merger": "vsearch",
		# Plan 2.3: "merge_first" (default: merge, then filter by expected errors) or "trim_first" (Trimmomatic, then merge).
		"order": "merge_first",
		"max_diffs": 10,
		"min_overlap": 10,
		"min_length": 200,
		"max_length": 500,
		"p_value": 0.01,
		"max_uncalled_base": 0.0,
		"threads": 4,
		"test": 1,
	})
	trimmomatic_params: Dict = field(default_factory=lambda: {
		"leading": 3,
		"trailing": 3,
		"window_size": 4,
		"window_quality": 20,
		# 50, matching the Setup field, which is what every UI run already used while
		# this said 200 — the run's parameters depended on the entry point.
		#
		# Aligned DOWN, against the first instinct, because 200 was measured to be the
		# wrong instrument. On the COI/Leray run it would have discarded 14 536 merges
		# (8.00%), of which 92.82% were valid 313 bp amplicons whose R2 had merely been
		# quality-trimmed just below the threshold — spending 8% of the data to remove
		# the 1.27% of merges with genuinely frail overlap. MINLEN acts on a single read
		# before the overlap is known; the quantity actually at risk is PEAR's
		# ``min_overlap`` (still 10, and still able to accept an 11 bp junction). That
		# is the parameter to raise, and doing so re-baselines the golden, so it is a
		# decision of its own rather than a side effect of this one.
		"minlen": 50,
	})
	vsearch_params: Dict = field(default_factory=lambda: {
		"fastq_maxee": 1.0,
		"fastq_minlen": 200,
		"id": 0.97,
		"sintax_cutoff": 0.8,
		# The smallest cluster allowed to SEED an OTU. Configurable via
		# PARAFISH_MIN_UNIQUE_SIZE; see core.config.MIN_UNIQUE_SIZE for the default (1)
		# and the measurements behind it. Not a literal here: the value is a scientific
		# choice a study makes, not a constant of the code.
		"min_unique_size": MIN_UNIQUE_SIZE,
		"threads": 8,
		# Plan 1.2: the identity a SINTAX call needs, per rank, against the reference it
		# was classified with (databases.identity_floor). Recorded with the run.
		"identity_floor": {"species": 97.0, "genus": 95.0, "family": 90.0},
		# Plan 1.7: what counts as a detection in databases/<set>/metrics/detections.csv
		# (databases.database_metrics). The abundance table is never filtered.
		"detection_min_reads": 3,
		"detection_min_relative_abundance": 0.0,
		# Plan 1.7: decontam's prevalence threshold (contaminants.csv): a feature scoring
		# under it, presence skewed toward the negative controls, is a contaminant.
		"contaminant_threshold": 0.1,
		# Plan 3.6: ask NCBI and BOLD again what they already answered (databases/remote_cache.py).
		"remote_fresh": False,
		# Plan 3.7: delete the reads after each step and the pooled sequences when a run
		# succeeds (core/disk.py); the tables, sequences and metrics stay.
		"delete_intermediates": False,
	})
	dada2_params: Dict = field(default_factory=lambda: {
		"truncLen_F": 0,
		"truncLen_R": 0,
		"maxEE_F": 2,
		"maxEE_R": 2,
		"truncQ": 2,
		"ref_fasta": None,
		"multithread": True,
		# Plan 2.6 (analysis.dada2_runner): the reads DADA2 denoises, pseudo-pooling, and
		# truncation lengths chosen from the read qualities when truncLen is 0 / 0.
		"input": "primer_trimmed",
		"pool": "false",
		"trunc_auto": True,
		# Seeds learnErrors(randomize = TRUE); see analysis.dada2_runner.DEFAULT_DADA2_SEED.
		"seed": 42,
	})
	mafft_params: Dict = field(default_factory=lambda: {
		"mode": "auto",
		"adjust_direction": True,
		"threads": 8,
	})
	phylo_params: Dict = field(default_factory=lambda: {
		"model": "GTR+G",
		"bs_metric": "fbp",
		"bs_trees": 10,
		"threads": 8,
		"seed": 42,
		"fasttree_gamma": True,
		# Plan 3.7: above this many features a RAxML-NG tree (hybrid or robust) becomes a
		# FastTree one: the ML tree of the 4,767 MiCOI OTUs took 7 h 20 min. 0 = never.
		"fast_above": 1000,
		"fasttree_gtr": True,
	})
	bold_params: Dict = field(default_factory=lambda: {
		"db": 1,
		"mode": 2,
		"thresholds": [97, 95, 90, 85],
	})


@dataclass
class DatabaseConfig:
	"""Database selection settings derived from marker and source."""

	marker: str
	source: str
	reference_path: Optional[Path] = None

