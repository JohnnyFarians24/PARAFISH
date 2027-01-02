"""Callbacks related to the sample upload stage."""

from __future__ import annotations

import base64
import io
from datetime import datetime, timezone
import re
import tempfile
import os
import shutil
import stat
import subprocess
import zipfile
from pathlib import Path, PurePosixPath
from typing import Any

from dash import ALL, Input, Output, State, callback_context, html, no_update
from dash.exceptions import PreventUpdate

from ui.runtime_state import (
	build_run_config,
	decode_upload_content,
	project_run_dir,
	resolve_default_dada2_reference,
	serialize_run_config,
)
from core.path_guard import NameRefused, upload_name
from ui.components.sample_table import render_sample_table


PAIR_PATTERNS = (
	re.compile(r"(?i)(?P<base>.*?)(?:[_\-.]?r(?P<mate>[12]))$"),
	re.compile(r"(?i)(?P<base>.*?)(?:[_\-.]?read(?P<mate>[12]))$"),
)


def _normalize_uploaded_files(contents, filenames):
	if not contents or not filenames:
		return []
	if not isinstance(contents, list):
		contents = [contents]
	if not isinstance(filenames, list):
		filenames = [filenames]
	return [{"content": content, "filename": filename} for content, filename in zip(contents, filenames)]


def _sample_key(filename: str) -> str:
	base, _ = _split_filename(filename)
	return _slug(base)


def _split_filename(filename: str) -> tuple[str, str | None]:
	name = PurePosixPath(filename).name
	stem = re.sub(r"\.(fastq|fq)(\.gz)?$", "", name, flags=re.IGNORECASE)
	for pattern in PAIR_PATTERNS:
		match = pattern.match(stem)
		if match:
			base = match.group("base").rstrip("_-. ")
			return base or stem, str(match.group("mate"))
	return stem, None


def _slug(value: str) -> str:
	value = re.sub(r"[^A-Za-z0-9]+", "_", value).strip("_")
	return value.lower() or "sample"


def parse_sample_names(filenames: list[str]):
    from collections import defaultdict

    from analysis.sample_parsing import parse_fastq_name

    parsed = [parse_fastq_name(f) for f in filenames]

    # Agrupa por (base normalizada sem sufixos raw/R1/R2, marker)
    groups: dict[tuple, dict] = defaultdict(lambda: {"files": [], "parsed": []})

    for filename, p in zip(filenames, parsed):
        # Remove "raw" residual do base
        base = re.sub(r"(?i)[_\.-]?raw$", "", p.internal_sample_id).strip("_.-") or p.internal_sample_id
        key = (base, p.marker or "OTHER")
        groups[key]["files"].append(filename)
        groups[key]["parsed"].append(p)

    samples = []
    idx = 0
    # The _01, _02 ... suffix is one counter across all groups, so it must not depend on
    # the order the browser hands the files over: uploading B before A used to swap their
    # numbers (aptl64b_02 in one run, aptl64b_01 in the next), and two runs of the same
    # files could not be joined by sample id. Groups are numbered in the alphabetical order
    # of their first file, and the files within a group alphabetically.
    for (base, marker), group in sorted(groups.items(), key=lambda item: (min(item[1]["files"]), item[0])):
        ordered = sorted(zip(group["files"], group["parsed"]), key=lambda pair: pair[0])
        files_list = [f for f, _ in ordered]
        parsed_list = [p for _, p in ordered]

        # Separa SE (extendedFrags/assembled) de PE
        se_files = [(f, p) for f, p in zip(files_list, parsed_list) if p.mode == "SE"]
        pe_files = [(f, p) for f, p in zip(files_list, parsed_list) if p.mode == "PE"]

        # Each SE file is its own sample
        for f, p in se_files:
            idx += 1
            internal = f"{_slug(base)}_{idx:02d}"
            samples.append({
                "internal_sample_id": internal,
                "internal_id": internal,
                "display_label": p.display_label,
                "mode": "SE",
                "kind": "SE",
                "marker": marker,
                "status": "ready",
                "selected": True,
                "paths": {"se": f},
                "r1": f,
                "r2": None,
            })

        # PE: agrupa por pares (mate 1 + mate 2)
        # By name: by order, a file without its pair shifted all the ones after it.
        r1_files = [(f, p) for f, p in pe_files if p.mate == 1]
        r2_files = [(f, p) for f, p in pe_files if p.mate == 2]
        pairs = []
        for first in list(r1_files):
            second = next((item for item in r2_files if item[1].pair == first[1].pair), None)
            if second:
                pairs.append((first, second))
                r1_files.remove(first)
                r2_files.remove(second)
        for (f1, p1), (f2, p2) in pairs:
            idx += 1
            internal = f"{_slug(base)}_{idx:02d}"
            samples.append({
                "internal_sample_id": internal,
                "internal_id": internal,
                "display_label": p1.display_label,
                "mode": "PE",
                "kind": "PE",
                "marker": marker,
                "status": "ready",
                "selected": True,
                "paths": {"r1": f1, "r2": f2},
                "r1": f1,
                "r2": f2,
            })
        # One file of a pair, alone: it is used as single-end, and the table says what is missing.
        for f, p in r1_files + r2_files:
            idx += 1
            internal = f"{_slug(base)}_{idx:02d}"
            samples.append({
                "internal_sample_id": internal,
                "internal_id": internal,
                "display_label": p.display_label,
                "mode": "SE",
                "kind": "SE",
                "marker": marker,
                "status": f"no R{3 - p.mate}",
                "status_color": "amber",
                "selected": True,
                "paths": {"se": f},
                "r1": f,
                "r2": None,
            })

    return samples


def _write_uploaded_files(entries: list[dict], project_data: dict | None) -> tuple[Path, list[dict]]:
	run_root = project_run_dir(project_data)
	raw_dir = run_root / "input"
	raw_dir.mkdir(parents=True, exist_ok=True)
	written = []
	for entry in entries:
		filename = upload_name(entry["filename"])
		file_path = raw_dir / filename
		content = entry["content"]
		file_bytes = decode_upload_content(content) if isinstance(content, str) else bytes(content)
		file_path.write_bytes(file_bytes)
		written.append({"filename": filename, "path": str(file_path), "size": file_path.stat().st_size})
	return run_root, written


def _save_samples(samples: list[dict], files: list[dict], run_root, project_data) -> dict:
	samples_store = {
		"files": files,
		"samples": samples,
		"run_root": str(run_root),
		"updated_at": datetime.now(timezone.utc).replace(microsecond=0).isoformat().replace("+00:00", "Z"),
	}
	return remember_samples(project_data, samples_store)


def remember_samples(project_data, samples_store):
	"""Keep the samples with their project, so that it opens the same after a switch or on another computer.

	Every callback that changes the samples ends here. Only loading the files did, so the host,
	type, group and selection were lost when the project was opened again, without a word, and a
	run repeated then had no host and no blanks.
	"""
	active_id = (project_data or {}).get("active_id")
	active_project = ((project_data or {}).get("projects") or {}).get(active_id)
	if active_id and active_project is not None:
		from core.project_store import save_project_bundle

		save_project_bundle(active_id, active_project, samples_store)
	return samples_store


def store_made_samples(made: list[dict], files: list[dict], project_data, existing_samples_data) -> tuple[dict, dict]:
	"""Plan 5.2: the samples a sheet made, in the store. They replace the ones that had the same files."""
	used = {path for sample in made for path in (sample["r1_path"], sample["r2_path"]) if path}
	kept = [sample for sample in (existing_samples_data or {}).get("samples") or [] if not used & {sample.get("r1_path"), sample.get("r2_path")}]
	taken = {sample.get("internal_id") for sample in kept}
	for sample in made:
		name, number = sample["internal_id"], 1
		while sample["internal_id"] in taken:
			number += 1
			sample["internal_id"] = sample["internal_sample_id"] = f"{name}_{number}"
		taken.add(sample["internal_id"])
	known = (existing_samples_data or {}).get("files") or []
	paths = {item.get("path") for item in known}
	files = known + [item for item in files if item["path"] in used - paths]
	run_root = project_run_dir(project_data)
	run_root.mkdir(parents=True, exist_ok=True)
	run_config = build_run_config(project_data, {"samples": made})
	run_config.dada2_params["ref_fasta"] = resolve_default_dada2_reference()
	return _save_samples(kept + made, files, run_root, project_data), serialize_run_config(run_config)


def _samples_from_files(written_files: list[dict], run_root: Path, project_data, existing_samples_data, headline: str, preview: str | None = None, location: str | None = None):
	"""Samples from FASTQ files already on disk (uploaded, or in a server data folder), merged into the store."""
	from core.fastq_check import fastq_problem

	problems = {item["filename"]: problem for item in written_files if (problem := fastq_problem(item["path"]))}
	written_files = [item for item in written_files if item["filename"] not in problems]
	left_out = html.Div(
		[html.Div(f"{len(problems)} file(s) left out:")] + [html.Div(f"{name} {problem}.", className="small") for name, problem in list(problems.items())[:10]],
		className="status-pill badge badge-red",
	)
	if not written_files:
		return no_update, no_update, left_out
	filenames_only = [item["filename"] for item in written_files]
	samples = parse_sample_names(filenames_only)
	for sample in samples:
		base = sample["display_label"]
		for item in written_files:
			item_base, mate = _split_filename(item["filename"])
			if item_base == base and mate == "1":
				sample["r1_path"] = item["path"]
			if item_base == base and mate == "2":
				sample["r2_path"] = item["path"]
		if "r1_path" not in sample:
			match = next((item for item in written_files if _split_filename(item["filename"])[0] == base), None)
			if match:
				sample["r1_path"] = match["path"]
				sample["r2_path"] = None
		if not sample.get("r2_path"):
			sample["r2_path"] = None
	run_config = build_run_config(project_data, {"samples": samples})
	run_config.dada2_params["ref_fasta"] = resolve_default_dada2_reference()
	if getattr(run_config, "analysis_method", "vsearch") in {"dada2", "both"} and not run_config.dada2_params.get("ref_fasta"):
		run_config.dada2_params["ref_fasta"] = None
	status_children = [
		html.Div(headline, className="status-pill"),
		html.Div(f"{len(samples)} sample group(s) detected in {location or run_root}", className="mini-note"),
	]
	if problems:
		status_children.append(left_out)
	alone = [sample["r1"] for sample in samples if str(sample.get("status", "")).startswith("no R")]
	if alone:
		names = ", ".join(alone[:5]) + (f" and {len(alone) - 5} more" if len(alone) > 5 else "")
		status_children.append(html.Div(f"The other file of the pair was not found for {names}: used as single-end reads.", className="status-pill badge badge-amber"))
	if preview:
		status_children.append(html.Div(preview[:80], className="mini-note"))
	existing_samples = (existing_samples_data or {}).get("samples") or []
	existing_ids = {s["internal_id"] for s in existing_samples if s.get("internal_id")}
	new_samples = [s for s in samples if s.get("internal_id") not in existing_ids]
	merged_samples = existing_samples + new_samples

	existing_files = (existing_samples_data or {}).get("files") or []
	merged_files = existing_files + written_files
	for sample in merged_samples:
		r1_name = PurePosixPath(sample["r1"]).name if sample.get("r1") else None
		r2_name = PurePosixPath(sample["r2"]).name if sample.get("r2") else None
		for item in written_files:
			if r1_name and item["filename"] == r1_name:
				sample["r1_path"] = item["path"]
				sample["paths"]["r1"] = item["path"]
			if r2_name and item["filename"] == r2_name:
				sample["r2_path"] = item["path"]
				sample["paths"]["r2"] = item["path"]
		# SE fallback
		if not sample.get("r1_path"):
			se_name = PurePosixPath(sample["r1"]).name if sample.get("r1") else None
			match = next((item for item in written_files if item["filename"] == se_name), None)
			if match:
				sample["r1_path"] = match["path"]
				sample["paths"]["r1"] = match["path"]
		sample["r2_path"] = sample.get("r2_path") or None
	samples_store = _save_samples(merged_samples, merged_files, run_root, project_data)
	return (
		samples_store,
		serialize_run_config(run_config),
		status_children,
	)


# Left free on the disk when an archive is unpacked.
DISK_RESERVE_BYTES = 1_000_000_000
# An archive through the page is unpacked in memory; this when the free memory is unknown.
DEFAULT_UNPACKED_BYTES = 2_000_000_000


class ArchiveRefused(ValueError):
	"""An uploaded archive that would fill the server's disk or memory."""


def _refuse_oversized(name: str, unpacked: int, limit: int, of_what: str) -> None:
	"""A small archive can unpack to thousands of times its size (plan 4.4): stop before, not after."""
	if unpacked > max(0, limit):
		raise ArchiveRefused(
			f"{name} unpacks to {unpacked / 1e9:.1f} GB and only {max(0, limit) / 1e9:.1f} GB {of_what} can be used for it. "
			f"Nothing was loaded."
		)


def _memory_for_uploads() -> int:
	"""Half of the free memory: the page, and any run in it, need the rest."""
	from core.preflight import available_memory_bytes

	available = available_memory_bytes()
	return available // 2 if available else DEFAULT_UNPACKED_BYTES


def _move_into_run(files: list[Path], input_dir: Path) -> list[dict]:
	"""Move uploaded files into the run's input folder; a ZIP gives its FASTQ members, read as a stream."""
	import shutil
	import zipfile

	input_dir.mkdir(parents=True, exist_ok=True)
	written = []
	fastq = (".fastq", ".fq", ".fastq.gz", ".fq.gz")
	for path in files:
		if path.name.lower().endswith(".zip"):
			with zipfile.ZipFile(path) as archive:
				members = [
					member for member in archive.infolist()
					if not member.is_dir() and member.filename.lower().endswith(fastq) and not PurePosixPath(member.filename).name.startswith(".")
				]
				_refuse_oversized(path.name, sum(member.file_size for member in members), shutil.disk_usage(input_dir).free - DISK_RESERVE_BYTES, "of disk")
				for member in members:
					name = upload_name(member.filename)
					target = input_dir / name
					with archive.open(member) as source, target.open("wb") as sink:
						shutil.copyfileobj(source, sink, 8 * 1024 * 1024)
					written.append({"filename": name, "path": str(target), "size": target.stat().st_size})
			path.unlink(missing_ok=True)
			continue
		if not path.name.lower().endswith(fastq):
			continue
		target = input_dir / path.name
		shutil.move(str(path), target)
		written.append({"filename": path.name, "path": str(target), "size": target.stat().st_size})
	try:
		files[0].parent.rmdir()
	except (OSError, IndexError):
		pass
	return written


def _extract_and_collect_fastqs(contents_list, filenames_list, temp_dir):
	"""
	Recebe ficheiros uploaded (base64). Extrai ZIPs.
	Retorna lista de (nome_ficheiro, bytes) de todos os FASTQs encontrados.
	"""
	del temp_dir
	fastq_files = []
	fastq_extensions = {".fastq", ".fq", ".fastq.gz", ".fq.gz"}

	for content, filename in zip(contents_list or [], filenames_list or []):
		_, content_b64 = content.split(",", 1)
		raw_bytes = base64.b64decode(content_b64)

		if filename.lower().endswith(".zip"):
			with zipfile.ZipFile(io.BytesIO(raw_bytes)) as zf:
				_refuse_oversized(filename, sum(info.file_size for info in zf.infolist()), _memory_for_uploads(), "of memory")
				for member in zf.namelist():
					member_path = Path(member)
					if member_path.name.startswith(".") or member.endswith("/"):
						continue
					suffix = "".join(member_path.suffixes[-2:]).lower()
					if suffix in fastq_extensions or member_path.suffix.lower() in fastq_extensions:
						fastq_files.append((member_path.name, zf.read(member)))
		elif filename.lower().endswith(".rar"):
			fastq_files.extend(_extract_rar(raw_bytes))
		elif any(filename.lower().endswith(ext) for ext in fastq_extensions):
			fastq_files.append((filename, raw_bytes))

	return fastq_files


RAR_SIGNATURE = b"Rar!\x1a\x07"


def _is_plain_file(path: Path) -> bool:
	"""A regular file with one name: not a symbolic link, nor a hard link to a file elsewhere."""
	info = path.lstat()
	return stat.S_ISREG(info.st_mode) and info.st_nlink == 1


def _extract_rar(content_bytes: bytes) -> list[tuple[str, bytes]]:
	"""Extract FASTQ-like files from RAR archive bytes using system tools.

	This attempts to use `unrar` first, falling back to `bsdtar` if available.
	Returns a list of (filename, bytes) for extracted FASTQ files.

	Only plain files are read back (plan 4.4). An archive can hold a link to any file of the
	server, and reading the link gave that file's content as a sample. bsdtar also opens
	other formats whatever the name says, so the content must be a RAR.
	"""
	if not content_bytes.startswith(RAR_SIGNATURE):
		return []
	fastq_extensions = {".fastq", ".fq", ".fastq.gz", ".fq.gz"}
	with tempfile.TemporaryDirectory(prefix="parafish_rar_") as tmp_dir:
		# write the uploaded bytes to a temp rar file
		temp_rar = Path(tmp_dir) / "upload.rar"
		temp_rar.write_bytes(content_bytes)
		# try unrar then bsdtar
		unrar_bin = shutil.which("unrar")
		bsdtar_bin = shutil.which("bsdtar")
		extracted = False
		try:
			if unrar_bin:
				# extract quietly to tmp_dir
				subprocess.run([unrar_bin, "x", "-y", str(temp_rar), str(tmp_dir)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=600)
				extracted = True
			elif bsdtar_bin:
				subprocess.run([bsdtar_bin, "-xvf", str(temp_rar), "-C", str(tmp_dir)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=600)
				extracted = True
		except Exception:
			# extraction failed
			extracted = False
		if not extracted:
			return []
		# walk tmp_dir and collect fastq files
		plain = [Path(root) / name for root, _, files in os.walk(tmp_dir) for name in files]
		plain = [path for path in plain if path != temp_rar and _is_plain_file(path)]
		_refuse_oversized("The RAR", sum(path.stat().st_size for path in plain), _memory_for_uploads(), "of memory")
		results: list[tuple[str, bytes]] = []
		for path in plain:
			suffix = "".join(path.suffixes[-2:]).lower()
			if suffix in fastq_extensions or path.suffix.lower() in fastq_extensions:
				try:
					results.append((path.name, path.read_bytes()))
				except OSError:
					# skip unreadable
					continue
		return results


def _decode_preview(content: str | None) -> str:
	if not content:
		return ""
	try:
		if isinstance(content, str):
			_, encoded = content.split(",", 1)
			decoded = base64.b64decode(encoded)
		else:
			decoded = bytes(content)
		return decoded[:120].decode("utf-8", errors="ignore")
	except Exception:
		return ""


def register_callbacks(app: Any) -> None:
	@app.callback(
		Output("store-samples", "data"),
		Output("store-run-config", "data", allow_duplicate=True),
		Output("samples-upload-status", "children"),
		Input("upload-fastq", "contents"),
		State("upload-fastq", "filename"),
		State("store-project", "data"),
		State("store-samples", "data"),
		prevent_initial_call=True,
	)
	def _ingest_upload(contents, filenames, project_data, existing_samples_data):
		entries = _normalize_uploaded_files(contents, filenames)
		if not entries:
			return no_update, no_update, no_update
		has_rar = any(str(entry["filename"]).lower().endswith(".rar") for entry in entries)
		try:
			fastq_entries = _extract_and_collect_fastqs(
				[entry["content"] for entry in entries],
				[entry["filename"] for entry in entries],
				temp_dir=None,
			)
			for filename, _ in fastq_entries:
				upload_name(filename)
		except (ArchiveRefused, NameRefused) as exc:
			return no_update, no_update, html.Div(str(exc), className="status-pill badge badge-red")
		if not fastq_entries:
			message = "RAR not supported, please use ZIP" if has_rar else "No FASTQ files found in the upload."
			warning_class = "status-pill badge badge-red" if has_rar else "status-pill"
			return no_update, no_update, html.Div(message, className=warning_class)
		normalized_entries = [{"filename": filename, "content": raw_bytes} for filename, raw_bytes in fastq_entries]
		run_root, written_files = _write_uploaded_files(normalized_entries, project_data)
		preview = _decode_preview(normalized_entries[0]["content"])
		return _samples_from_files(written_files, run_root, project_data, existing_samples_data, "Upload complete", preview)

	# Plan 3.5: the files the page sent in parts (core/chunked_upload.py) become samples.
	@app.callback(
		Output("store-samples", "data", allow_duplicate=True),
		Output("store-run-config", "data", allow_duplicate=True),
		Output("samples-upload-status", "children", allow_duplicate=True),
		Input("store-chunked-upload", "data"),
		State("store-project", "data"),
		State("store-samples", "data"),
		prevent_initial_call=True,
	)
	def _ingest_chunked_upload(upload, project_data, existing_samples_data):
		from core.chunked_upload import finished_files

		if not upload or not upload.get("batch"):
			raise PreventUpdate
		files = finished_files(upload["batch"])
		if not files:
			return no_update, no_update, html.Div("The upload left no complete file.", className="status-pill badge badge-red")
		run_root = project_run_dir(project_data)
		try:
			written = _move_into_run(files, run_root / "input")
		except (ArchiveRefused, NameRefused) as exc:
			return no_update, no_update, html.Div(str(exc), className="status-pill badge badge-red")
		if not written:
			return no_update, no_update, html.Div("No FASTQ files found in the upload.", className="status-pill")
		return _samples_from_files(written, run_root, project_data, existing_samples_data, "Upload complete")

	@app.callback(
		Output("samples-table", "children"),
		Input("store-samples", "data"),
	)
	def _render_samples_table(samples_data):
		samples = (samples_data or {}).get("samples") if isinstance(samples_data, dict) else samples_data
		if not samples:
			return html.Div(render_sample_table([], selectable=True), className="card")
		return html.Div(render_sample_table(samples, selectable=True), className="card")

	@app.callback(
		Output("store-samples", "data", allow_duplicate=True),
		Output("samples-table", "children", allow_duplicate=True),
		Output("samples-upload-status", "children", allow_duplicate=True),
		Input("btn-clear-samples", "n_clicks"),
		State("store-project", "data"),
		prevent_initial_call=True,
	)
	def _clear_samples(n_clicks, project_data):
		if not n_clicks:
			raise PreventUpdate
		return remember_samples(project_data, {}), render_sample_table([], selectable=True), html.Div("Samples cleared.", className="status-pill")

	@app.callback(
		Output("store-samples", "data", allow_duplicate=True),
		Input({"type": "sample-checkbox", "index": ALL, "table": ALL}, "value"),
		State("store-samples", "data"),
		State("store-project", "data"),
		prevent_initial_call=True,
	)
	def _update_sample_selection(_checkbox_values, samples_data, project_data):
		return remember_samples(project_data, _apply_per_sample_edit(samples_data, "selected", bool, default=True))

	def _apply_per_sample_edit(samples_data, field, coerce, default=None):
		"""Write the edited cells back into the sample store, keyed by pattern id.

		The value comes with the cell that changed. It cannot be taken by position from the
		values of the callback: those are of every cell, and the edited one is any of them.

		Re-rendering the sample table recreates these inputs, which fires the
		callback again with unchanged values. Bailing out when nothing actually
		changed stops that from becoming an update loop.
		"""
		import json

		if not callback_context.triggered or samples_data is None:
			raise PreventUpdate
		samples = (samples_data or {}).get("samples") or []
		by_id = {sample.get("internal_id"): sample for sample in samples}
		changed = False
		for trigger in callback_context.triggered:
			try:
				sample_index = json.loads(trigger["prop_id"].rsplit(".", 1)[0]).get("index")
			except (ValueError, KeyError):
				continue
			sample = by_id.get(sample_index)
			if sample is None:
				continue
			new_value = coerce(trigger.get("value"))
			if sample.get(field, default) != new_value:
				sample[field] = new_value
				changed = True
		if not changed:
			raise PreventUpdate
		return {**samples_data, "samples": samples}

	@app.callback(
		Output("store-samples", "data", allow_duplicate=True),
		Input({"type": "sample-type", "index": ALL, "table": ALL}, "value"),
		State("store-samples", "data"),
		State("store-project", "data"),
		prevent_initial_call=True,
	)
	def _update_sample_type(_type_values, samples_data, project_data):
		# Plan 1.7: the type decides is_control too (every control stays out of diversity).
		from core.models import SAMPLE, sample_type_of

		updated = _apply_per_sample_edit(samples_data, "sample_type", lambda value: sample_type_of(value))
		for sample in updated.get("samples") or []:
			sample["sample_type"] = sample_type_of(sample.get("sample_type"), bool(sample.get("is_control")) and not sample.get("sample_type"))
			sample["is_control"] = sample["sample_type"] != SAMPLE
		return remember_samples(project_data, updated)

	@app.callback(
		Output("store-samples", "data", allow_duplicate=True),
		Input({"type": "sample-group", "index": ALL, "table": ALL}, "value"),
		State("store-samples", "data"),
		State("store-project", "data"),
		prevent_initial_call=True,
	)
	def _update_sample_group(_group_values, samples_data, project_data):
		return remember_samples(project_data, _apply_per_sample_edit(samples_data, "group", lambda value: (str(value).strip() or None) if value else None))

	@app.callback(
		Output("store-samples", "data", allow_duplicate=True),
		Input({"type": "sample-host", "index": ALL, "table": ALL}, "value"),
		State("store-samples", "data"),
		State("store-project", "data"),
		prevent_initial_call=True,
	)
	def _update_sample_host(_host_values, samples_data, project_data):
		# Plan 1.6: the declared host species, written like a binomial.
		return remember_samples(project_data, _apply_per_sample_edit(samples_data, "host", lambda value: (" ".join(str(value).replace("_", " ").split()) or None) if value else None))
