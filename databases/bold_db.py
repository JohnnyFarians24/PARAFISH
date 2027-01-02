"""BOLD reference database helpers."""

from __future__ import annotations

import csv
import json
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.request
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
from typing import List, Optional, Tuple

try:
	import pandas as pd
except Exception:  # pragma: no cover
	pd = None

from core.config import BOLD_CACHE_ROOT, BOLDIGGER_PYTHON, BOLDIGGER_TIMEOUT_SEC, get_bold_credentials
from core.models import StepOutput
from databases import remote_cache


# boldigger3 < 2.0 crashes with ``TypeError: 'int' object is not callable`` in
# id_engine.main() (it calls ``pbar.total(...)`` instead of assigning to it)
# whenever BOLD requeues an incomplete download — which happens on essentially
# every real run. The bug is present in every 1.x release up to 1.6.3 and was
# fixed upstream in the 2.x/3.x line, so 2.0 is the hard minimum.
MIN_BOLDIGGER_VERSION: Tuple[int, ...] = (2, 0)


def _boldigger_base_command() -> List[str]:
	# An explicitly configured interpreter wins over PATH discovery: BOLDIGGER_PYTHON
	# exists precisely to point at a separate env, which it could never do while a
	# stale ``boldigger3`` on PATH took priority.
	if BOLDIGGER_PYTHON:
		return [BOLDIGGER_PYTHON, "-m", "boldigger3"]
	if shutil.which("boldigger3"):
		return ["boldigger3"]
	return ["boldigger3"]


def boldigger_available() -> bool:
	return bool(shutil.which("boldigger3")) or bool(
		BOLDIGGER_PYTHON and (shutil.which(BOLDIGGER_PYTHON) or os.path.isfile(BOLDIGGER_PYTHON))
	)


@lru_cache(maxsize=1)
def boldigger_version() -> Optional[Tuple[int, ...]]:
	"""Return the installed boldigger3 version, or ``None`` if undetectable."""
	if not boldigger_available():
		return None
	try:
		completed = subprocess.run(
			[*_boldigger_base_command(), "--version"],
			capture_output=True,
			text=True,
			timeout=120,
		)
	except Exception:
		# An undetectable version must never block a run; callers treat None as
		# "assume the installed CLI is fine".
		return None
	streams = "\n".join(part for part in (completed.stdout, completed.stderr) if isinstance(part, str))
	# boldigger3 prints the bare version on a line of its own, but surrounds it with
	# noise (dependency-install chatter, "version is outdated", tracebacks). Only a
	# whole-line match is safe: a loose search happily picks the "3.12" out of a
	# ``.../lib/python3.12/site-packages/...`` path in a traceback.
	match = None
	for line in streams.splitlines():
		found = re.fullmatch(r"\s*(?:boldigger3\s+)?(\d+)\.(\d+)(?:\.(\d+))?\s*", line)
		if found:
			match = found
	if match is None:
		return None
	return tuple(int(part) for part in match.groups() if part is not None)


def _format_version(version: Optional[Tuple[int, ...]]) -> str:
	return ".".join(str(part) for part in version) if version else "desconhecida"


def find_local_bold_db(db_path: Path) -> Optional[Path]:
	"""Return the local BOLD DuckDB (``*.ddb``) file, if one has been downloaded."""
	try:
		if db_path.is_file() and db_path.suffix == ".ddb":
			return db_path
		if db_path.is_dir():
			return next(iter(sorted(db_path.glob("*.ddb"))), None)
	except OSError:
		return None
	return None


# Exactly the columns boldigger3's ``download_db`` projects out of the BOLD parquet.
# add_metadata LEFT JOINs against them, so the table must exist with these names even
# when we have no rows to put in it.
_BOLD_METADATA_COLUMNS = (
	"processid VARCHAR",
	"sex VARCHAR",
	"life_stage VARCHAR",
	"inst VARCHAR",
	'"country/ocean" VARCHAR',
	"identified_by VARCHAR",
	"identification_method VARCHAR",
	"coord VARCHAR",
	"nuc VARCHAR",
	"marker_code VARCHAR",
)


def bold_metadata_db_status(ddb_path: Path) -> tuple[bool, int]:
	"""``(has_bold_public_table, row_count)`` for a local BOLD DuckDB."""
	try:
		import duckdb
	except ImportError:
		return False, 0
	try:
		with duckdb.connect(str(ddb_path), read_only=True) as con:
			tables = [name for (name,) in con.execute("SHOW TABLES").fetchall()]
			if "bold_public" not in tables:
				return False, 0
			return True, int(con.execute("SELECT count(*) FROM bold_public").fetchone()[0])
	except Exception:
		return False, 0


def ensure_bold_metadata_db(db_dir: Path) -> tuple[Optional[Path], Optional[str]]:
	"""Guarantee a ``*.ddb`` that boldigger3 v3 can actually open. Returns (path, note).

	boldigger3 v3 splits the work: ``id_engine`` fetches the hits (taxonomy and
	% identity) from BOLD's remote API, and only ``add_metadata`` touches this local
	database — purely to LEFT JOIN cosmetic specimen fields (sex, institution,
	country) onto them.

	Building the real database means materialising a 2.3 GB parquet into DuckDB,
	which the OOM killer terminates on a small machine — leaving behind the empty,
	table-less ``.ddb`` we found here. ``add_metadata`` then aborts on
	"table bold_public does not exist", destroying an identification that had already
	succeeded.

	An empty-but-well-formed ``bold_public`` costs nothing and makes that LEFT JOIN
	resolve to NULLs, so the run completes with full taxonomy and identity. The only
	thing lost is metadata the pipeline never consumed.
	"""
	try:
		import duckdb
	except ImportError:
		return find_local_bold_db(db_dir), None

	db_dir = Path(db_dir)
	existing = find_local_bold_db(db_dir)
	if existing is not None:
		has_table, rows = bold_metadata_db_status(existing)
		if has_table and rows > 0:
			return existing, None
		if has_table:
			return existing, "Local BOLD database has no records: specimen metadata will come back empty."
		target = existing
		note = (
			f"The local BOLD database ({existing.name}) is empty — the BOLD download finished the "
			f"parquet but ran out of memory building the DuckDB. An empty metadata table was "
			f"created so identification can still run: the taxonomy and the % identity "
			f"come from the remote BOLD API and are unaffected; only the specimen metadata "
			f"(sex, institution, country) is left blank."
		)
	else:
		db_dir.mkdir(parents=True, exist_ok=True)
		target = db_dir / "BOLD_metadata_empty.ddb"
		note = (
			"No local BOLD database. An empty metadata table was created: identification "
			"(taxonomy and % identity) comes from the remote BOLD API and works regardless."
		)

	try:
		with duckdb.connect(str(target)) as con:
			con.execute(f"CREATE TABLE IF NOT EXISTS bold_public ({', '.join(_BOLD_METADATA_COLUMNS)})")
	except Exception as exc:
		return existing, f"Could not prepare the local BOLD database: {exc}"
	return target, note


@dataclass(frozen=True)
class BOLDConfig:
	db_path: Path
	db_source: int = 1
	mode: int = 2
	thresholds: List[int] = field(default_factory=lambda: [97, 95, 90, 85])
	timeout: int = BOLDIGGER_TIMEOUT_SEC  # without a new answer, not in all
	# Plan 3.6: kept answers given before this moment (seconds) are not taken. None: the usual age.
	answers_since: Optional[float] = None

	def validate(self) -> List[str]:
		errors: List[str] = []
		if not boldigger_available():
			errors.append("boldigger3 not found on PATH and BOLDIGGER_PYTHON is not set. Install with: pip install 'boldigger3>=3'")
		else:
			# When the version cannot be determined, assume the caller knows what it
			# is doing rather than blocking the run on a guess.
			version = boldigger_version()
			if version is not None and version < MIN_BOLDIGGER_VERSION:
				errors.append(
					f"boldigger3 {_format_version(version)} has a known bug (id_engine calls 'pbar.total(...)') "
					f"that crashes identification as soon as BOLD re-queues a download. "
					f"Update with: pip install -U 'boldigger3>=3'"
				)
		# NOTE: deliberately no local-*.ddb check. ``identify`` queries the remote
		# BOLD v5 engine and never opens a local database, so requiring one here only
		# blocked runs that would have worked.
		if self.db_source not in range(1, 9):
			errors.append(f"db_source deve ser 1-8, recebido: {self.db_source}")
		if self.mode not in (1, 2, 3):
			errors.append(f"mode deve ser 1, 2 ou 3, recebido: {self.mode}")
		if len(self.thresholds) != 4:
			errors.append(f"thresholds deve ter 4 valores, recebido: {self.thresholds}")
		return errors


def _sanitize_fasta_for_bold(input_path: Path, output_path: Path) -> dict[str, str]:
	"""Strip VSEARCH-style ;size= and ;tax= suffixes from FASTA headers.

	Returns mapping of sanitized_id -> original_header for result annotation.
	"""
	mapping: dict[str, str] = {}
	with input_path.open("r", encoding="utf-8", errors="replace") as src, output_path.open("w", encoding="utf-8") as dst:
		for line in src:
			if line.startswith(">"):
				original = line[1:].strip()
				clean = original.split(";")[0].strip()
				mapping[clean] = original
				dst.write(f">{clean}\n")
			else:
				dst.write(line)
	return mapping


def _remap_bold_output_ids(output_path: Path, header_mapping: dict[str, str]) -> None:
	if not output_path.exists() or not header_mapping:
		return

	def _remap_value(value):
		text = str(value).strip()
		key = text.split(";")[0].strip()
		return header_mapping.get(key, text)

	def _candidate_id_columns(columns: list[str]) -> list[str]:
		preferred = ["ASV_ID", "asv_id", "qseqid", "id", "seq_id", "query"]
		return [column for column in preferred if column in columns]

	name = output_path.name.lower()
	is_parquet = name.endswith(".parquet") or name.endswith(".parquet.snappy")

	# First try structured readers/writers for real parquet/xlsx outputs.
	if pd is not None:
		try:
			if is_parquet:
				df = pd.read_parquet(output_path)
				columns = _candidate_id_columns(list(df.columns))
				if not columns and len(df.columns) > 0:
					columns = [df.columns[0]]
				for column in columns:
					df[column] = df[column].map(_remap_value)
				df.to_parquet(output_path, index=False)
				return
			if output_path.suffix.lower() in {".xlsx", ".xls"}:
				df = pd.read_excel(output_path)
				columns = _candidate_id_columns(list(df.columns))
				if not columns and len(df.columns) > 0:
					columns = [df.columns[0]]
				for column in columns:
					df[column] = df[column].map(_remap_value)
				df.to_excel(output_path, index=False)
				return
		except Exception:
			pass

	# Text fallback for CSV-like test fixtures.
	try:
		text = output_path.read_text(encoding="utf-8")
	except Exception:
		return
	if not text.strip() or "\x00" in text:
		return
	try:
		dialect = csv.Sniffer().sniff(text[:4096]) if text.strip() else csv.excel
	except Exception:
		dialect = csv.excel
	rows = list(csv.DictReader(text.splitlines(), dialect=dialect))
	if not rows:
		return
	fieldnames = list(rows[0].keys())
	columns = _candidate_id_columns(fieldnames)
	if not columns and fieldnames:
		columns = [fieldnames[0]]
	for row in rows:
		for column in columns:
			row[column] = _remap_value(row.get(column, ""))
	with output_path.open("w", newline="", encoding="utf-8") as handle:
		writer = csv.DictWriter(handle, fieldnames=fieldnames)
		writer.writeheader()
		writer.writerows(rows)


def _boldigger_command(fasta_path: Path, config: BOLDConfig) -> List[str]:
	"""Build the ``boldigger3 identify`` command line for the installed version.

	The two CLI generations are not compatible, and which one you get depends on
	which interpreter ``BOLDIGGER_PYTHON`` points at:

	* 3.x — ``identify <fasta> <db_path>``. Hits come from the remote BOLD v5 engine,
	  but specimen metadata is joined from a locally downloaded DuckDB, so the
	  ``*.ddb`` positional is REQUIRED and argparse fails without it.
	* 1.x — ``identify <fasta>``. Fully remote; an extra positional is rejected with
	  "unrecognized arguments".
	"""
	positionals = [str(fasta_path)]
	version = boldigger_version()
	if version is not None and version >= MIN_BOLDIGGER_VERSION:
		local_db = find_local_bold_db(config.db_path)
		if local_db is not None:
			positionals.append(str(local_db))
	return [
		*_boldigger_base_command(),
		"identify",
		*positionals,
		"--db",
		str(config.db_source),
		"--mode",
		str(config.mode),
		"--thresholds",
		*[str(value) for value in config.thresholds],
	]


def _find_boldigger_outputs(output_dir: Path, fasta_stem: str) -> dict[str, Path]:
	"""Locate the files boldigger3 actually wrote.

	boldigger3 3.x writes into a ``boldigger3_data`` subdirectory next to the
	input FASTA, while 1.x wrote straight beside it. Both layouts (and the old
	``boldigger_result.*`` names) are probed so the runner survives an upgrade.
	"""
	data_dir = output_dir / "boldigger3_data"
	found: dict[str, Path] = {}
	candidates = {
		"bold_parquet": [
			data_dir / f"{fasta_stem}_identification_result.parquet.snappy",
			output_dir / f"{fasta_stem}_identification_result.parquet.snappy",
			output_dir / f"{fasta_stem}_identification_result.parquet",
			output_dir / "boldigger_result.parquet",
		],
		"bold_xlsx": [
			data_dir / f"{fasta_stem}_identification_result.xlsx",
			output_dir / f"{fasta_stem}_identification_result.xlsx",
			output_dir / "boldigger_result.xlsx",
		],
	}
	for key, paths in candidates.items():
		for path in paths:
			if path.exists() and path.stat().st_size > 0:
				found[key] = path
				break
	if not found:
		# Last resort: any identification result the tool may have named differently.
		for path in sorted(output_dir.rglob("*identification_result*")):
			if path.suffix.lower() in {".xlsx", ".xls"}:
				found.setdefault("bold_xlsx", path)
			elif "parquet" in path.name.lower():
				found.setdefault("bold_parquet", path)
	return found


# BOLD's public portal answers 503 whenever it is busy, and boldigger3's
# additional-data phase maps only {200, 404, 500} — so a 503 raises KeyError and
# takes the whole run down. The identification itself has already succeeded and been
# persisted by then, so a retry resumes rather than restarting.
BOLD_ATTEMPTS = 3
BOLD_RETRY_BACKOFF_SEC = 30


def _read_id_engine_hits(output_dir: Path, fasta_stem: str):
	"""Raw BOLD identification hits, from whichever store the installed version wrote.

	Both generations persist the hits — taxonomy, ``pct_identity``, ``process_id`` —
	before the fragile metadata phase runs, which is exactly what makes recovery
	possible when that phase dies:

	* 3.x — DuckDB at ``boldigger3_data/<stem>.duckdb``, table ``id_engine_results``.
	* 1.x — HDF at ``<stem>_result_storage.h5.lz``, key ``/results_unsorted``.
	"""
	if pd is None:
		return None

	for candidate in (
		output_dir / "boldigger3_data" / f"{fasta_stem}.duckdb",
		*sorted(output_dir.rglob("*.duckdb")),
	):
		if not candidate.exists() or candidate.stat().st_size == 0:
			continue
		try:
			import duckdb

			with duckdb.connect(str(candidate), read_only=True) as con:
				tables = [name for (name,) in con.execute("SHOW TABLES").fetchall()]
				# final_results is the metadata-joined table; id_engine_results is the
				# raw one that exists even when the metadata phase never ran.
				for table in ("final_results", "id_engine_results"):
					if table in tables:
						frame = con.execute(f"SELECT * FROM {table}").fetchdf()
						if frame is not None and not frame.empty:
							return frame
		except Exception:
			continue

	for candidate in (
		output_dir / f"{fasta_stem}_result_storage.h5.lz",
		*sorted(output_dir.rglob("*_result_storage.h5.lz")),
	):
		if not candidate.exists() or candidate.stat().st_size == 0:
			continue
		try:
			with pd.HDFStore(candidate, mode="r") as store:
				if "/results_unsorted" in store.keys():
					frame = store["/results_unsorted"]
					if frame is not None and not frame.empty:
						return frame
		except Exception:
			continue
	return None


# BOLD's own convention: how similar a hit must be before it is allowed to name a
# taxon at a given rank. 97% identity supports a species; 90% supports a family.
_BOLD_RANK_BY_THRESHOLD = ["Species", "Genus", "Family", "Order"]
_BOLD_RANK_ORDER = ["Phylum", "Class", "Order", "Family", "Genus", "Species"]


def _match_rank_column(rank: str, columns) -> Optional[str]:
	"""The DataFrame column holding a rank, matched case-insensitively.

	BOLDigger3 3.x writes the Linnaean ranks LOWERCASE (``phylum``..``species``) in the
	``id_engine_results`` DuckDB, but ``_BOLD_RANK_ORDER`` is capitalised (for the output
	table and the case-insensitive consensus reader). Matching input columns by exact case
	found nothing and blanked every rank even for a 99% hit — a positive BOLD result would
	arrive with identity but no taxonomy. Match by folded case so the real lowercase store,
	and any capitalised variant, both resolve.
	"""
	target = rank.strip().lower()
	for column in columns:
		if str(column).strip().lower() == target:
			return str(column)
	return None


def select_bold_top_hits(hits, thresholds: List[int]) -> "pd.DataFrame":
	"""Collapse BOLD's many hits per query into one top hit each.

	Mirrors boldigger3's own ``select_top_hit``: the best identity in the group
	decides how deep the call is allowed to go, and the winning taxon at that rank is
	the most frequent one among the hits that clear the threshold. Ranks below the
	permitted level are left blank rather than guessed.
	"""
	rows = []
	for query_id, group in hits.groupby("id", sort=False):
		identities = group["pct_identity"].astype(float)
		top_identity = float(identities.max())

		level = "Class"
		cutoff = 0.0
		for index, rank in enumerate(_BOLD_RANK_BY_THRESHOLD):
			if index < len(thresholds) and top_identity >= float(thresholds[index]):
				level = rank
				cutoff = float(thresholds[index])
				break

		eligible = group[identities >= cutoff] if cutoff else group
		if eligible.empty:
			eligible = group

		row = {"id": query_id, "pct_identity": round(top_identity, 3)}
		allowed = _BOLD_RANK_ORDER[: _BOLD_RANK_ORDER.index(level) + 1]
		for rank in _BOLD_RANK_ORDER:
			source_col = _match_rank_column(rank, eligible.columns)
			if source_col is None or rank not in allowed:
				row[rank] = ""
				continue
			values = eligible[source_col].dropna().astype(str)
			values = values[values.str.strip().astype(bool)]
			row[rank] = values.mode().iloc[0] if not values.empty else ""
		for extra in ("bin_uri", "process_id"):
			if extra in eligible.columns and not eligible[extra].dropna().empty:
				row[extra] = str(eligible[extra].dropna().iloc[0])
		rows.append(row)
	return pd.DataFrame(rows)


def _salvage_bold_results(output_dir: Path, fasta_stem: str, config: BOLDConfig) -> dict[str, Path]:
	"""Rebuild BOLD's result tables from the identification hits already on disk.

	boldigger3 runs in three phases: identify (remote), join specimen metadata from
	the local DuckDB, then select the top hit. Both failure modes we hit — the
	``KeyError: 503`` when BOLD rate-limits, and the missing ``bold_public`` table —
	strike in phase two or three, *after* phase one has already persisted every hit
	with its full taxonomy and % identity.

	So the identification is never actually the thing that failed, and throwing it
	away would be the real loss. Re-deriving the top hit here recovers a complete,
	usable result; only cosmetic specimen metadata is missing.
	"""
	hits = _read_id_engine_hits(output_dir, fasta_stem)
	if hits is None or hits.empty:
		return {}
	if "id" not in hits.columns or "pct_identity" not in hits.columns:
		return {}
	hits = hits.dropna(subset=["id", "pct_identity"])
	if hits.empty:
		return {}

	files: dict[str, Path] = {}
	# Every hit, so the ranked hits table can offer the runner-up.
	all_hits_path = output_dir / "bold_all_hits.csv"
	hits.to_csv(all_hits_path, index=False)
	files["bold_all_hits_csv"] = all_hits_path

	top = select_bold_top_hits(hits, list(config.thresholds))
	if not top.empty:
		top_path = output_dir / "bold_top_hit.csv"
		top.to_csv(top_path, index=False)
		files["bold_parquet"] = top_path  # consumed by the consensus reader
	return files


# ── answers kept as they arrive (plan 3.6) ───────────────────────────────
#
# BOLDigger3 3.x sends the sequences in small requests and writes each answer to
# boldigger3_data/request_id_<n>_<name>.parquet.snappy; when all have arrived it moves them to
# the table id_engine_results of <name>.duckdb, and it never asks for an id that is already in
# that table. So the files are read while it works, and in a later run the table is written
# beforehand with the answers already known: BOLDigger3 asks only for the others, and does the
# rest of its work on all of them exactly as if it had asked for all.

_ANSWER_COLUMNS = {
	"id": "VARCHAR", "phylum": "VARCHAR", "class": "VARCHAR", "order": "VARCHAR", "family": "VARCHAR", "genus": "VARCHAR", "species": "VARCHAR",
	"pct_identity": "DOUBLE", "process_id": "VARCHAR", "bin_uri": "VARCHAR", "request_date": "VARCHAR", "database": "BIGINT", "operating_mode": "BIGINT",
	"status": "VARCHAR", "fasta_order": "BIGINT",
}
_TRANSIENT = ("503", "KeyError", "ConnectionError", "Max retries", "timed out", "RemoteDisconnected", "NewConnectionError", "NameResolutionError", "ProtocolError")
_POLL_SEC = 2.0
BOLD_ADDRESS = "https://id.boldsystems.org/"


def _service_problem() -> str:
	"""Why BOLD cannot be reached from this computer, or ``""``.

	BOLDigger3 insists without saying so when the service is down or the network blocks it, and the run
	would be silent until the timeout.
	"""
	try:
		urllib.request.urlopen(BOLD_ADDRESS, timeout=20).close()
	except urllib.error.HTTPError:
		return ""  # it answered
	except (OSError, ValueError) as exc:
		return str(getattr(exc, "reason", "") or exc)[:200]
	return ""


def _read_sequences(fasta_path: Path) -> dict[str, str]:
	sequences: dict[str, list[str]] = {}
	name = None
	for line in fasta_path.read_text(encoding="utf-8", errors="replace").splitlines():
		if line.startswith(">"):
			name = (line[1:].split() or [""])[0]
			sequences[name] = []
		elif name is not None:
			sequences[name].append(line.strip())
	return {name: "".join(parts) for name, parts in sequences.items()}


def _answers_on_disk(data_dir: Path, stem: str, skip: set, finished: bool) -> dict[str, list[dict]]:
	"""``{id: rows}`` of the answers BOLDigger3 has written so far, besides those in ``skip``.

	The table is read only when BOLDigger3 has ``finished``: opening it locks it, and
	BOLDigger3 would fail for not being able to open its own file.
	"""
	frames = []
	for path in sorted(data_dir.glob("request_id_*.parquet.snappy")):
		try:
			frames.append(pd.read_parquet(path))
		except Exception:  # still being written: it is read the next time
			continue
	store = data_dir / f"{stem}.duckdb"
	if finished and store.is_file():
		try:
			import duckdb

			with duckdb.connect(str(store), read_only=True) as con:
				frames.append(con.execute("SELECT * FROM id_engine_results").fetchdf())
		except Exception:  # no table yet: it stopped before the first answers were moved
			pass
	found: dict[str, list[dict]] = {}
	for frame in frames:
		if "id" not in frame.columns:
			continue
		frame = frame[[column for column in _ANSWER_COLUMNS if column in frame.columns]]
		for name, group in frame.groupby("id", sort=False):
			if str(name) not in skip and str(name) not in found:
				kept = group.drop(columns=[column for column in ("id", "fasta_order") if column in group.columns]).astype(object)
				found[str(name)] = kept.where(kept.notna(), None).to_dict("records")
	return found


def _write_known_answers(data_dir: Path, stem: str, known: dict[str, list[dict]], order: list[str]) -> None:
	import duckdb

	data_dir.mkdir(parents=True, exist_ok=True)
	store = data_dir / f"{stem}.duckdb"
	store.unlink(missing_ok=True)
	place = {name: number for number, name in enumerate(order)}
	rows = [[name if column == "id" else place[name] if column == "fasta_order" else row.get(column) for column in _ANSWER_COLUMNS] for name, answers in known.items() for row in answers]
	with duckdb.connect(str(store)) as con:
		con.execute("CREATE TABLE id_engine_results (" + ", ".join(f'"{column}" {kind}' for column, kind in _ANSWER_COLUMNS.items()) + ")")
		if rows:
			con.executemany(f"INSERT INTO id_engine_results VALUES ({', '.join('?' * len(_ANSWER_COLUMNS))})", rows)


def _run_identify(command, *, input: str, cwd: str, timeout: float, tick=lambda: False) -> subprocess.CompletedProcess:
	"""Like ``subprocess.run(check=True)``, but ``timeout`` counts from the last news.

	``tick`` is called every few seconds and says whether something new arrived: a search that
	takes a day is fine while BOLD goes on answering, and one that stopped is ended.
	"""
	import tempfile

	with tempfile.TemporaryFile("w+", encoding="utf-8", errors="replace") as output:
		process = subprocess.Popen(command, stdin=subprocess.PIPE, stdout=output, stderr=subprocess.STDOUT, text=True, cwd=cwd)
		try:
			try:
				process.stdin.write(input)
				process.stdin.close()
			except OSError:
				pass
			last = time.monotonic()
			while True:
				try:
					process.wait(_POLL_SEC)
					break
				except subprocess.TimeoutExpired:
					pass
				if tick():
					last = time.monotonic()
				elif time.monotonic() - last > timeout:
					raise subprocess.TimeoutExpired(command, timeout)
		finally:
			if process.poll() is None:
				process.kill()
				process.wait()
		output.seek(0)
		text = output.read()
	if process.returncode:
		raise subprocess.CalledProcessError(process.returncode, command, output=text)
	return subprocess.CompletedProcess(command, 0, stdout=text, stderr="")


def _offline_command(fasta_path: Path, local_db: Path, config: BOLDConfig) -> List[str]:
	"""The last two phases of ``boldigger3 identify``, for when nothing is left to ask.

	The command itself starts by asking PyPI for its latest version, and fails without internet.
	"""
	thresholds = [*config.thresholds, *[97, 95, 90, 85, 75][len(config.thresholds):], 50]
	code = (
		"from boldigger3 import add_metadata, select_top_hit; "
		f"add_metadata.main(fasta_path={str(fasta_path)!r}, db_path={str(local_db)!r}); "
		f"select_top_hit.main(fasta_path={str(fasta_path)!r}, thresholds={thresholds!r})"
	)
	return [BOLDIGGER_PYTHON or sys.executable, "-c", code]


def _clear_kept_output(output_dir: Path) -> None:
	"""BOLDigger3 goes on from what it finds; an earlier search here must not be mixed with this one."""
	shutil.rmtree(output_dir / "boldigger3_data", ignore_errors=True)


def run_boldigger(fasta_path: Path, config: BOLDConfig, output_dir: Path, say=lambda _line: None) -> StepOutput:
	"""Run BOLDigger3 on a FASTA file and return a StepOutput.

	``say`` gets a line whenever the search moves on.
	"""
	output_dir.mkdir(parents=True, exist_ok=True)
	log_path = output_dir / "boldigger.log"
	sanitized_fasta = output_dir / "sanitized_input.fasta"
	header_mapping = _sanitize_fasta_for_bold(fasta_path, sanitized_fasta)

	errors = config.validate()
	if errors:
		log_path.write_text("\n".join(errors), encoding="utf-8")
		return StepOutput(step_name="boldigger", success=False, files={}, log=log_path, error_message="\n".join(errors))

	log_lines: list[str] = []

	# v3 needs a local DuckDB to exist and to hold a ``bold_public`` table, or its
	# metadata phase aborts and takes a successful identification down with it.
	version = boldigger_version()
	current = version is not None and version >= MIN_BOLDIGGER_VERSION
	if current:
		_, note = ensure_bold_metadata_db(config.db_path)
		if note:
			log_lines.append(note)

	with remote_cache.turn("BOLD", say):
		return _identify(sanitized_fasta, header_mapping, config, output_dir, log_path, log_lines, current, say)


def _identify(sanitized_fasta: Path, header_mapping, config: BOLDConfig, output_dir: Path, log_path: Path, log_lines: List[str], current: bool, say) -> StepOutput:
	stem, data_dir = sanitized_fasta.stem, output_dir / "boldigger3_data"
	sequences = _read_sequences(sanitized_fasta)
	answers = remote_cache.Answers("BOLD", {"db": config.db_source, "mode": config.mode}, config.answers_since)
	keeps = current and answers.enabled and pd is not None  # the older BOLDigger3 stores its answers in another way
	kept, known = {}, {}
	if keeps:
		_clear_kept_output(output_dir)
		kept = answers.get(sequences.values())
		known = {name: kept[sequence][0] for name, sequence in sequences.items() if sequence in kept}
		if known:
			_write_known_answers(data_dir, stem, known, list(sequences))
			log_lines.append(remote_cache.in_words(remote_cache.summary(kept, len(sequences) - len(known))))
			say(f"BOLD: {len(known)} of {len(sequences)} sequences were already answered")
	origin = remote_cache.summary(kept, len(sequences) - len(known))
	told = [time.monotonic()]

	def keep_new_answers(finished: bool = False) -> bool:
		if not keeps:
			return False
		new = {name: rows for name, rows in _answers_on_disk(data_dir, stem, set(known), finished).items() if name in sequences}
		if not new:
			return False
		answers.put({sequences[name]: rows for name, rows in new.items()})
		known.update(new)
		if time.monotonic() - told[0] > 60 or len(known) == len(sequences):
			told[0] = time.monotonic()
			say(f"BOLD: {len(known)} of {len(sequences)} sequences answered")
		return True

	# BOLDigger3 drives the public BOLD v5 identification engine and does not log
	# in, so credentials are optional. They are still forwarded on stdin when
	# configured, for builds that do prompt.
	credentials = get_bold_credentials()
	credential_input = f"{credentials.username}\n{credentials.password}\n" if credentials else "\n"

	last_error = ""
	for attempt in range(1, BOLD_ATTEMPTS + 1):
		local_db = find_local_bold_db(config.db_path)
		all_answered = keeps and sequences and len(known) == len(sequences) and local_db is not None
		command = _offline_command(sanitized_fasta, local_db, config) if all_answered else _boldigger_command(sanitized_fasta, config)
		log_lines.append(f"--- boldigger3 attempt {attempt}/{BOLD_ATTEMPTS}: {' '.join(command)}")
		try:
			problem = "" if all_answered else _service_problem()
			if problem:
				raise subprocess.CalledProcessError(1, command, output=f"ConnectionError: BOLD did not answer ({problem})")
			completed = _run_identify(command, input=credential_input, cwd=str(output_dir), timeout=config.timeout, tick=keep_new_answers)
			keep_new_answers(finished=True)
			log_lines.append((completed.stdout or "") + "\n" + (completed.stderr or ""))
			last_error = ""
			break
		except subprocess.TimeoutExpired:
			keep_new_answers(finished=True)
			last_error = f"BOLDigger3 exceeded the timeout of {config.timeout}s without a new answer from BOLD."
			log_lines.append(last_error)
			break
		except subprocess.CalledProcessError as exc:
			keep_new_answers(finished=True)
			output = (exc.stdout or "") + "\n" + (exc.stderr or "")
			log_lines.append(output)
			said = [line.strip() for line in output.splitlines() if line.strip()]
			last_error = f"boldigger3 failed: {(said[-1] if said else str(exc))[:400]}"
			# A 503 is BOLD rate-limiting us, and a lost connection comes back: waiting and
			# going on is the correct response, and what was answered is on disk.
			transient = any(sign in output for sign in _TRANSIENT)
			if transient and attempt < BOLD_ATTEMPTS:
				wait = BOLD_RETRY_BACKOFF_SEC * 4 ** (attempt - 1)
				log_lines.append(f"BOLD unavailable. Retrying in {wait}s...")
				say(f"BOLD: no answer from the service; trying again in {wait} s")
				time.sleep(wait)
				continue
			break

	files = _find_boldigger_outputs(output_dir, stem)
	salvaged = False
	unanswered = len(sequences) - len(known) if keeps else 0
	if not files and not unanswered:
		# boldigger3 never reached select_top_hit. Its identification results are
		# still on disk, so rebuild the top hits from them rather than losing the run.
		files = _salvage_bold_results(output_dir, stem, config)
		if files:
			salvaged = True
			log_lines.append(
				"BOLDigger3 crashed after identifying (known bug: it does not handle BOLD's 503 code). "
				"Results recovered from the identification store; only the extra specimen metadata "
				"(sex, institution) was lost."
			)

	for path in files.values():
		_remap_bold_output_ids(path, header_mapping)
	if answers.problem:
		log_lines.append(answers.problem)
	log_path.write_text("\n".join(log_lines), encoding="utf-8")

	if not files:
		message = last_error or "BOLDigger3 exited cleanly but produced no outputs."
		if known and unanswered and not answers.problem:
			message += f" {len(known)} of {len(sequences)} sequences are answered and kept: repeat the run from Databases and only the others are asked."
		return StepOutput(step_name="boldigger", success=False, files={}, log=log_path, error_message=message)

	if keeps:
		(output_dir / "bold_search.json").write_text(json.dumps({"db": config.db_source, "mode": config.mode, **origin}, indent=2), encoding="utf-8")
	return StepOutput(
		step_name="boldigger",
		success=True,
		files=files,
		log=log_path,
		error_message=("BOLD results salvaged after a boldigger3 failure (see log)." if salvaged else None),
		origin=remote_cache.in_words(origin) if keeps else "",
	)


def download_bold_db(target_dir: Path) -> bool:
	"""Download the BOLD DuckDB as an explicit setup step.

	This is the step that needs a BOLD account: ``download_db`` asks for the
	username with ``input()``, the password with ``getpass()`` and then an extra
	``yes/no`` confirmation, whereas ``identify`` only reads the resulting local
	``*.ddb`` file.

	Best effort only. ``getpass()`` reads from ``/dev/tty`` when one is attached,
	so piping the password in cannot be relied on from an interactive shell —
	prefer running ``boldigger3 download_db <dir>`` by hand once.
	"""
	target_dir.mkdir(parents=True, exist_ok=True)
	credentials = get_bold_credentials()
	if credentials is None:
		return False
	stdin_text = f"{credentials.username}\n{credentials.password}\nyes\n"
	try:
		subprocess.run(
			[*_boldigger_base_command(), "download_db", str(target_dir)],
			input=stdin_text,
			capture_output=True,
			text=True,
			check=True,
			timeout=7200,
		)
		return find_local_bold_db(target_dir) is not None
	except (OSError, subprocess.SubprocessError):
		return False


def get_bold_reference(marker: str) -> str:
	"""Legacy symbolic helper preserved for compatibility."""
	_ = BOLD_CACHE_ROOT
	return f"bold:{marker.lower()}"