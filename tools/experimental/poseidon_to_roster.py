#!/usr/bin/env python3
"""Experimental Poseidon package metadata adapter for Adaptive Kinship & Discovery.

Reads a Poseidon package (POSEIDON.yml + .janno + optional .ssf and .bib, or a
standalone .janno file) using Python 3.10+ stdlib only, validates Poseidon's
declared MD5 checksums, and emits:

  - roster.tsv           (ready for pack_panel.py --roster and Adaptive Kinship)
  - excluded.tsv         (profiles filtered by --min-snps, with reasons)
  - relations.tsv        (parsed Relation_To / Relation_Degree / Relation_Type pairs)
  - sequencing_runs.tsv  (parsed .ssf ENA/SRA run table, when present)
  - poseidon_manifest.tsv (package metadata, DOIs, MD5/SHA-256 provenance, sparsity audit)
  - identity_audit.tsv   (optional pre-flight overlap audit against --catalog)
  - lineage_lint.tsv     (optional pre-flight Y/mt notation audit against --trees)
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from hashlib import md5, sha256
import json
from pathlib import Path
import re
import sys
import unicodedata

MISSING_TOKENS = frozenset({"", "n/a", "na", "..", "-", "none", "null"})
LATIN_FOLD = str.maketrans({
    "ł": "l", "Ł": "l", "đ": "d", "Đ": "d", "ø": "o", "Ø": "o",
    "ß": "ss", "æ": "ae", "Æ": "ae", "œ": "oe", "Œ": "oe", "þ": "th", "Þ": "th",
})
VALID_SEX = frozenset({"M", "F", "U"})
AADR_SUFFIX_RE = re.compile(r"(?:\.(?:AG|SG|TW|DG|HO|WGC))+$")
NON_ALNUM_RE = re.compile(r"[^a-z0-9]+")
DOI_RE = re.compile(r"\bdoi\s*=\s*(?:\{([^}]+)\}|\"([^\"]+)\")", re.IGNORECASE)
PROVISIONAL_RE = re.compile(r"\?|\bpossibly\b|\blikely\b|\binconclusive\b|\bor\b|\s", re.IGNORECASE)


def file_hashes(path: Path) -> tuple[str, str, int]:
    """Return (md5_hex, sha256_hex, size_bytes) in a single streaming read."""
    h_md5 = md5()
    h_sha = sha256()
    total = 0
    with path.open("rb") as f:
        for block in iter(lambda: f.read(4 << 20), b""):
            h_md5.update(block)
            h_sha.update(block)
            total += len(block)
    return h_md5.hexdigest(), h_sha.hexdigest(), total


def clean_val(raw: str | None) -> str | None:
    if raw is None:
        return None
    s = raw.strip()
    if s.lower() in MISSING_TOKENS:
        return None
    return s


def split_parallel(raw: str | None) -> list[str | None]:
    """Split a Poseidon semicolon-delimited list preserving parallel positions."""
    if raw is None:
        return []
    s = raw.strip()
    if not s or s.lower() in MISSING_TOKENS:
        return []
    return [clean_val(part) for part in s.split(";")]


def split_tokens(raw: str | None) -> list[str]:
    return [tok for tok in split_parallel(raw) if tok is not None]


def _strip_yaml_comment(line: str) -> str:
    in_single = False
    in_double = False
    i = 0
    n = len(line)
    while i < n:
        ch = line[i]
        if ch == "'" and not in_double:
            if in_single and i + 1 < n and line[i + 1] == "'":
                i += 2
                continue
            in_single = not in_single
        elif ch == '"' and not in_single:
            if in_double and i > 0 and line[i - 1] == "\\":
                i += 1
                continue
            in_double = not in_double
        elif ch == "#" and not in_single and not in_double and (i == 0 or line[i - 1].isspace()):
            return line[:i].rstrip()
        i += 1
    return line.rstrip()


def _unquote_yaml_scalar(raw: str) -> str:
    s = raw.strip()
    if len(s) >= 2 and s[0] == "'" and s[-1] == "'":
        return s[1:-1].replace("''", "'")
    if len(s) >= 2 and s[0] == '"' and s[-1] == '"':
        inner = s[1:-1]
        return (
            inner.replace('\\"', '"')
            .replace("\\n", "\n")
            .replace("\\t", "\t")
            .replace("\\\\", "\\")
        )
    return s


def _needs_closing_quote(s: str) -> bool:
    if not s:
        return False
    if s[0] == "'":
        # Walk single-quoted string accounting for doubled '' escapes
        i = 1
        while i < len(s):
            if s[i] == "'":
                if i + 1 < len(s) and s[i + 1] == "'":
                    i += 2
                    continue
                return False
            i += 1
        return True
    if s[0] == '"':
        i = 1
        while i < len(s):
            if s[i] == "\\":
                i += 2
                continue
            if s[i] == '"':
                return False
            i += 1
        return True
    return False


def parse_poseidon_yml(path: Path) -> dict:
    """Parse POSEIDON.yml (v2.x / v3.x) without third-party YAML dependencies."""
    lines = path.read_text(encoding="utf-8").splitlines()
    data: dict = {}
    i = 0
    n = len(lines)

    def read_scalar_value(first_val: str, parent_indent: int, idx: int) -> tuple[str, int]:
        val = first_val.strip()
        if val in (">", "|", ">-", "|-"):
            fold = val.startswith(">")
            parts: list[str] = []
            idx += 1
            while idx < n:
                raw_ln = lines[idx]
                if not raw_ln.strip():
                    parts.append("")
                    idx += 1
                    continue
                ind = len(raw_ln) - len(raw_ln.lstrip(" "))
                if ind <= parent_indent:
                    break
                parts.append(raw_ln.strip())
                idx += 1
            joined = " ".join(p for p in parts if p) if fold else "\n".join(parts)
            return joined, idx

        # Handle multi-line quoted or folded plain scalars on indented continuation lines
        chunks = [val]
        idx += 1
        while idx < n:
            raw_ln = lines[idx]
            cleaned = _strip_yaml_comment(raw_ln)
            if not cleaned.strip():
                if _needs_closing_quote(" ".join(chunks)):
                    idx += 1
                    continue
                break
            ind = len(cleaned) - len(cleaned.lstrip(" "))
            if ind <= parent_indent:
                break
            if not _needs_closing_quote(" ".join(chunks)) and re.match(r"^[A-Za-z0-9_-]+\s*:", cleaned.lstrip()):
                break
            chunks.append(cleaned.strip())
            idx += 1
        return _unquote_yaml_scalar(" ".join(chunks)), idx

    while i < n:
        cleaned = _strip_yaml_comment(lines[i])
        if not cleaned.strip():
            i += 1
            continue
        indent = len(cleaned) - len(cleaned.lstrip(" "))
        if indent != 0:
            raise ValueError(f"Unexpected indentation on line {i + 1} of {path}: {lines[i]!r}")
        m = re.match(r"^([A-Za-z0-9_-]+)\s*:(.*)$", cleaned)
        if not m:
            raise ValueError(f"Malformed POSEIDON.yml line {i + 1}: {lines[i]!r}")
        key, rest = m.group(1), m.group(2).strip()
        if rest:
            val, i = read_scalar_value(rest, 0, i)
            data[key] = val
            continue

        # Nested block (mapping such as genotypeData, or list such as contributor)
        i += 1
        while i < n and not _strip_yaml_comment(lines[i]).strip():
            i += 1
        if i >= n:
            data[key] = None
            break
        first_sub = _strip_yaml_comment(lines[i])
        sub_indent = len(first_sub) - len(first_sub.lstrip(" "))
        stripped = first_sub.lstrip()
        if stripped.startswith("-"):
            # List of scalars or shallow mappings (e.g., contributor)
            items: list = []
            list_indent = sub_indent
            while i < n:
                cl = _strip_yaml_comment(lines[i])
                if not cl.strip():
                    i += 1
                    continue
                ind = len(cl) - len(cl.lstrip(" "))
                st = cl.lstrip()
                if ind < list_indent or (ind == 0 and not st.startswith("-")):
                    break
                if st.startswith("-"):
                    after = st[1:].strip()
                    if ":" in after:
                        mk = re.match(r"^([A-Za-z0-9_-]+)\s*:(.*)$", after)
                        if mk:
                            obj = {mk.group(1): _unquote_yaml_scalar(mk.group(2))}
                            i += 1
                            while i < n:
                                cl2 = _strip_yaml_comment(lines[i])
                                if not cl2.strip():
                                    i += 1
                                    continue
                                ind2 = len(cl2) - len(cl2.lstrip(" "))
                                st2 = cl2.lstrip()
                                if ind2 <= list_indent or st2.startswith("-"):
                                    break
                                mk2 = re.match(r"^([A-Za-z0-9_-]+)\s*:(.*)$", st2)
                                if mk2:
                                    v2, i = read_scalar_value(mk2.group(2), ind2, i)
                                    obj[mk2.group(1)] = v2
                                else:
                                    i += 1
                            items.append(obj)
                            continue
                    items.append(_unquote_yaml_scalar(after))
                    i += 1
                else:
                    i += 1
            data[key] = items
        elif sub_indent > 0:
            submap: dict[str, str] = {}
            while i < n:
                cl = _strip_yaml_comment(lines[i])
                if not cl.strip():
                    i += 1
                    continue
                ind = len(cl) - len(cl.lstrip(" "))
                if ind == 0:
                    break
                mk = re.match(r"^([A-Za-z0-9_-]+)\s*:(.*)$", cl.lstrip())
                if not mk:
                    raise ValueError(f"Malformed nested mapping on line {i + 1} of {path}: {lines[i]!r}")
                sv, i = read_scalar_value(mk.group(2), ind, i)
                submap[mk.group(1)] = sv
            data[key] = submap
        else:
            data[key] = None
    return data


def parse_bib_dois(bib_path: Path) -> list[str]:
    text = bib_path.read_text(encoding="utf-8", errors="replace")
    seen: list[str] = []
    for m in DOI_RE.finditer(text):
        doi = (m.group(1) or m.group(2) or "").strip()
        if doi and doi not in seen:
            seen.append(doi)
    return seen


def parse_int_or_none(raw: str | None) -> int | None:
    s = clean_val(raw)
    if s is None:
        return None
    try:
        return int(round(float(s)))
    except ValueError:
        return None


def parse_float_or_none(raw: str | None) -> float | None:
    s = clean_val(raw)
    if s is None:
        return None
    try:
        return float(s)
    except ValueError:
        return None


def audit_contamination(
    raw_val: str | None,
    raw_meas: str | None,
    sex: str,
    threshold: float,
) -> tuple[str, list[str]]:
    """Sex-aware audit of parallel semicolon-separated Contamination / Contamination_Meas."""
    vals = split_parallel(raw_val)
    meas = split_parallel(raw_meas)
    if not vals:
        return "", []
    # Broadcast single measurement label when multiple values share one method, or label generically
    if len(meas) == 1 and len(vals) > 1:
        meas = meas * len(vals)
    elif len(meas) < len(vals):
        meas = meas + [None] * (len(vals) - len(meas))

    summary_parts: list[str] = []
    flags: list[str] = []
    for v_raw, m_raw in zip(vals, meas):
        if v_raw is None:
            continue
        label = (m_raw or "contam").strip()
        label_l = label.lower()
        # Extract clean short method tag (e.g. ANGSD[v0.935] -> angsd)
        short = re.sub(r"\[.*\]", "", label_l).strip() or "contam"
        try:
            val = float(v_raw)
        except ValueError:
            summary_parts.append(f"{short}={v_raw}")
            flags.append(f"contam_unparsed:{short}={v_raw}")
            continue
        if "angsd" in short and sex == "F":
            summary_parts.append(f"{short}={val:.4g}(female_XX_ignored)")
            continue
        summary_parts.append(f"{short}={val:.4g}")
        if val > 1.0:
            flags.append(f"contam_scale_check:{short}={val:g}")
        elif val > threshold:
            flags.append(f"contam_{short}={val:.4f}")
    return ";".join(summary_parts), flags


def classify_lineage(system: str, raw: str | None, tree_branches: set[str] | None) -> tuple[str, str, str]:
    """Return (status, normalized_or_raw, note) for a Poseidon Y or mtDNA label."""
    val = clean_val(raw)
    if val is None:
        return "missing", "", ""
    low = val.lower()
    if low in ("n/a (female)", "n/a (<2x)", "n/a (sex unknown)", "rcrs", "inconclusive"):
        return "missing", val, "archive_placeholder"
    if ";" in val:
        return "multi_branch", val, "semicolon_multi_branch"
    if PROVISIONAL_RE.search(val):
        return "provisional", val, "provisional_or_free_text"
    if tree_branches is None:
        return "reported", val, ""
    if val in tree_branches:
        return "known_tree_branch", val, ""
    # Check stripped base (trailing * or private-mutation +... suffix)
    base = re.split(r"[+*]", val, maxsplit=1)[0].strip()
    if base and base != val and base in tree_branches:
        return "unmapped_label", val, f"base_in_tree:{base}"
    return "unmapped_label", val, "absent_from_trees_tsv"


def normalize_token(s: str) -> str:
    folded = unicodedata.normalize("NFKD", s.translate(LATIN_FOLD))
    ascii_only = folded.encode("ascii", "ignore").decode("ascii").lower()
    return NON_ALNUM_RE.sub("", ascii_only)


def site_keys(site: str) -> set[str]:
    """Return normalized full site token and primary site token before '(' or ','."""
    keys: set[str] = set()
    full = normalize_token(site)
    if len(full) >= 4:
        keys.add(full)
    head = re.split(r"[(,]", site, maxsplit=1)[0]
    head_tok = normalize_token(head)
    if len(head_tok) >= 4:
        keys.add(head_tok)
    return keys


def strip_aadr_suffix(s: str) -> str:
    return AADR_SUFFIX_RE.sub("", s.strip())


def load_catalog_index(catalog_dir: Path) -> dict:
    """Index merged.jsonl, identities.tsv, and regional people.tsv for pre-flight overlap checks."""
    merged_path = catalog_dir / "merged.jsonl"
    if not merged_path.is_file():
        raise FileNotFoundError(f"Catalog merged.jsonl not found under {catalog_dir}")
    by_id: dict[str, dict] = {}
    by_stem: dict[str, set[str]] = defaultdict(set)
    by_master: dict[str, set[str]] = defaultdict(set)
    by_site_skel: dict[tuple[str, str], set[str]] = defaultdict(set)
    by_site: dict[str, list[tuple[str, float | None]]] = defaultdict(list)

    with merged_path.open(encoding="utf-8") as f:
        for line in f:
            row = json.loads(line)
            if row.get("kind") != "person":
                continue
            pid = row["id"]
            nets = ",".join(row.get("source_networks") or row.get("networks") or ())
            site = row.get("site") or ""
            mean_ce = parse_float_or_none(str(row.get("mean_ce", "")))
            by_id[pid] = dict(id=pid, networks=nets, site=site, mean_ce=mean_ce)
            by_stem[strip_aadr_suffix(pid).lower()].add(pid)
            for sk in site_keys(site):
                by_site[sk].append((pid, mean_ce))

    id_tsv = catalog_dir / "identities.tsv"
    if id_tsv.is_file():
        with id_tsv.open(encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                pid = (r.get("id") or "").strip()
                mid = clean_val(r.get("master_id"))
                if pid and mid:
                    by_master[mid.lower()].add(pid)
                skel = clean_val(r.get("skeletal_code"))
                if pid and skel and len(normalize_token(skel)) >= 3:
                    nskel = normalize_token(skel)
                    for sk in site_keys(r.get("site") or ""):
                        by_site_skel[(sk, nskel)].add(pid)

    ctx_dir = catalog_dir / "context"
    if ctx_dir.is_dir():
        for ptsv in sorted(ctx_dir.glob("*/people.tsv")):
            with ptsv.open(encoding="utf-8", newline="") as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    pid = (r.get("genetic_id") or r.get("id") or "").strip()
                    if not pid or pid not in by_id:
                        continue
                    mid = clean_val(r.get("master_id"))
                    if mid:
                        by_master[mid.lower()].add(pid)
                    skel = clean_val(r.get("skeletal_code"))
                    if skel and len(normalize_token(skel)) >= 3:
                        nskel = normalize_token(skel)
                        for sk in site_keys(r.get("site") or r.get("locality") or by_id[pid]["site"]):
                            by_site_skel[(sk, nskel)].add(pid)

    return dict(
        by_id=by_id,
        by_stem=by_stem,
        by_master=by_master,
        by_site_skel=by_site_skel,
        by_site=by_site,
    )


def load_trees(trees_path: Path) -> dict[str, set[str]]:
    branches: dict[str, set[str]] = {"Y": set(), "mt": set()}
    with trees_path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not reader.fieldnames or not {"system", "branch"} <= set(reader.fieldnames):
            raise ValueError(f"Expected 'system' and 'branch' columns in {trees_path}")
        for r in reader:
            sys_name = (r["system"] or "").strip()
            br = (r["branch"] or "").strip()
            if sys_name in branches and br:
                branches[sys_name].add(br)
                parent = (r.get("parent") or "").strip()
                if parent:
                    branches[sys_name].add(parent)
    return branches


def parse_ssf(ssf_path: Path) -> list[dict[str, str]]:
    out: list[dict[str, str]] = []
    with ssf_path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not reader.fieldnames:
            return out
        # Column name is poseidon_IDs in Poseidon SSF spec
        id_col = "poseidon_IDs" if "poseidon_IDs" in reader.fieldnames else reader.fieldnames[0]
        for r in reader:
            pids = split_tokens(r.get(id_col))
            if not pids:
                continue
            for pid in pids:
                out.append(dict(
                    poseidon_id=pid,
                    run_accession=clean_val(r.get("run_accession")) or "",
                    study_accession=clean_val(r.get("study_accession")) or "",
                    sample_accession=clean_val(r.get("sample_accession")) or "",
                    secondary_sample_accession=clean_val(r.get("secondary_sample_accession")) or "",
                    library_name=clean_val(r.get("library_name")) or "",
                    library_layout=clean_val(r.get("library_layout")) or "",
                    library_strategy=clean_val(r.get("library_strategy")) or "",
                    udg=clean_val(r.get("udg")) or "",
                    library_built=clean_val(r.get("library_built")) or "",
                    read_count=clean_val(r.get("read_count")) or "",
                    submitted_ftp=clean_val(r.get("submitted_ftp")) or "",
                    submitted_md5=clean_val(r.get("submitted_md5")) or "",
                    fastq_ftp=clean_val(r.get("fastq_ftp")) or "",
                    fastq_bytes=clean_val(r.get("fastq_bytes")) or "",
                    fastq_md5=clean_val(r.get("fastq_md5")) or "",
                ))
    return out


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def resolve_inputs(args: argparse.Namespace) -> tuple[dict, Path, Path, Path | None, Path | None]:
    """Return (yml_meta, pkg_dir, janno_path, ssf_path, bib_path)."""
    if args.package is not None:
        pkg = args.package
        if pkg.is_dir():
            yml_path = pkg / "POSEIDON.yml"
            pkg_dir = pkg
        else:
            yml_path = pkg
            pkg_dir = pkg.parent
        if not yml_path.is_file():
            raise FileNotFoundError(f"POSEIDON.yml not found at {yml_path}")
        meta = parse_poseidon_yml(yml_path)
        janno_rel = meta.get("jannoFile")
        if not janno_rel:
            raise ValueError(f"POSEIDON.yml at {yml_path} does not declare jannoFile")
        janno_path = pkg_dir / janno_rel
        if not janno_path.is_file():
            raise FileNotFoundError(f"Declared jannoFile not found: {janno_path}")
        ssf_path = args.ssf
        if ssf_path is None and meta.get("sequencingSourceFile"):
            cand = pkg_dir / meta["sequencingSourceFile"]
            if cand.is_file():
                ssf_path = cand
            else:
                raise FileNotFoundError(f"Declared sequencingSourceFile not found: {cand}")
        bib_path = None
        if meta.get("bibFile"):
            cand = pkg_dir / meta["bibFile"]
            if cand.is_file():
                bib_path = cand
            else:
                raise FileNotFoundError(f"Declared bibFile not found: {cand}")
        meta["_yml_path"] = yml_path
        return meta, pkg_dir, janno_path, ssf_path, bib_path

    # Standalone --janno mode
    janno_path = args.janno
    if not janno_path.is_file():
        raise FileNotFoundError(f"Missing .janno file: {janno_path}")
    return {}, janno_path.parent, janno_path, args.ssf, None


def verify_poseidon_checksums(meta: dict, pkg_dir: Path, verify: bool) -> list[dict[str, str]]:
    """Hash package files and optionally verify Poseidon's declared MD5 checksums."""
    records: list[dict[str, str]] = []
    yml_path = meta.get("_yml_path")
    if isinstance(yml_path, Path) and yml_path.is_file():
        f_md5, f_sha, f_sz = file_hashes(yml_path)
        records.append(dict(
            kind="file", name="poseidon_yml", value=yml_path.name,
            size_bytes=str(f_sz), md5=f_md5, md5_status="present", sha256=f_sha,
        ))

    checks: list[tuple[str, str | None, str | None]] = [
        ("janno", meta.get("jannoFile"), meta.get("jannoFileChkSum")),
        ("ssf", meta.get("sequencingSourceFile"), meta.get("sequencingSourceFileChkSum")),
        ("bib", meta.get("bibFile"), meta.get("bibFileChkSum")),
    ]
    gdata = meta.get("genotypeData")
    if isinstance(gdata, dict):
        checks.extend([
            ("geno", gdata.get("genoFile"), gdata.get("genoFileChkSum")),
            ("snp", gdata.get("snpFile"), gdata.get("snpFileChkSum")),
            ("ind", gdata.get("indFile"), gdata.get("indFileChkSum")),
        ])

    for label, rel, expected_md5 in checks:
        if not rel:
            continue
        p = pkg_dir / rel
        if not p.is_file():
            if label in ("geno", "snp", "ind") and not verify:
                records.append(dict(
                    kind="file", name=label, value=rel,
                    size_bytes="", md5="", md5_status="missing_unchecked", sha256="",
                ))
                continue
            raise FileNotFoundError(f"Declared Poseidon file {label} not found: {p}")
        f_md5, f_sha, f_sz = file_hashes(p)
        status = "no_chksum"
        if expected_md5:
            exp = expected_md5.strip().lower()
            if f_md5 == exp:
                status = "md5_ok"
            elif verify:
                raise ValueError(
                    f"POSEIDON.yml MD5 mismatch for {rel}: expected {exp}, got {f_md5}"
                )
            else:
                status = f"md5_mismatch_unchecked(expected={exp})"
        records.append(dict(
            kind="file", name=label, value=rel,
            size_bytes=str(f_sz), md5=f_md5, md5_status=status, sha256=f_sha,
        ))
    return records


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--package", type=Path, help="Poseidon package directory or path to POSEIDON.yml")
    src.add_argument("--janno", type=Path, help="Standalone Poseidon .janno file (without POSEIDON.yml)")
    ap.add_argument("--ssf", type=Path, help="Optional .ssf sequencing source file override")
    ap.add_argument("--out", type=Path, required=True, help="Fresh output directory")
    ap.add_argument("--min-snps", type=int, default=0,
                    help="Minimum Nr_SNPs threshold to retain in roster.tsv (default: 0; filtered rows go to excluded.tsv)")
    ap.add_argument("--master-id-column", default="auto",
                    help="Column for master_id ('auto' tries Individual_ID then unique Alternative_IDs then Poseidon_ID)")
    ap.add_argument("--contam-threshold", type=float, default=0.05,
                    help="Contamination fraction threshold for QC warnings (default: 0.05; female ANGSD ignored)")
    ap.add_argument("--no-verify-checksums", action="store_true",
                    help="Skip failing on POSEIDON.yml MD5 checksum verification (still hashes files)")
    ap.add_argument("--catalog", type=Path,
                    help="Optional genetic-networks release directory (e.g. current/) for pre-flight identity audit")
    ap.add_argument("--trees", type=Path,
                    help="Optional trees.tsv (from genetic-networks context/merged/trees.tsv) for Y/mt notation linting")
    args = ap.parse_args(argv)

    if args.out.exists() and any(args.out.iterdir()):
        raise ValueError(f"Output directory {args.out} already exists and is non-empty; choose a fresh directory")

    meta, pkg_dir, janno_path, ssf_path, bib_path = resolve_inputs(args)
    file_manifest = verify_poseidon_checksums(meta, pkg_dir, verify=not args.no_verify_checksums)
    if not file_manifest:
        # Standalone --janno mode
        j_md5, j_sha, j_sz = file_hashes(janno_path)
        file_manifest.append(dict(
            kind="file", name="janno", value=janno_path.name,
            size_bytes=str(j_sz), md5=j_md5, md5_status="standalone", sha256=j_sha,
        ))
        if ssf_path is not None and ssf_path.is_file():
            s_md5, s_sha, s_sz = file_hashes(ssf_path)
            file_manifest.append(dict(
                kind="file", name="ssf", value=ssf_path.name,
                size_bytes=str(s_sz), md5=s_md5, md5_status="standalone", sha256=s_sha,
            ))

    dois = parse_bib_dois(bib_path) if bib_path is not None else []
    pkg_title = meta.get("title") or janno_path.stem
    poseidon_ver = meta.get("poseidonVersion") or ""
    pkg_ver = meta.get("packageVersion") or ""
    gdata = meta.get("genotypeData") if isinstance(meta.get("genotypeData"), dict) else {}

    with janno_path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not reader.fieldnames or "Poseidon_ID" not in reader.fieldnames:
            raise ValueError(f"{janno_path} is missing required 'Poseidon_ID' column")
        fieldnames = list(reader.fieldnames)
        raw_rows = list(reader)
    if not raw_rows:
        raise ValueError(f"Empty .janno file: {janno_path}")

    # Determine Y haplogroup column (Poseidon v3 uses Y_Haplogroup; some v2 packages use Y_Haplogroup_ISOGG)
    y_col = "Y_Haplogroup" if "Y_Haplogroup" in fieldnames else (
        "Y_Haplogroup_ISOGG" if "Y_Haplogroup_ISOGG" in fieldnames else ""
    )
    mat_col = "Source_Material" if "Source_Material" in fieldnames else (
        "Source_Tissue" if "Source_Tissue" in fieldnames else ""
    )

    # First pass: unique Poseidon_ID check and candidate master_id frequencies
    all_pids: set[str] = set()
    cand_mid_counts: Counter[str] = Counter()
    cand_mids: list[str] = []
    for row_no, r in enumerate(raw_rows, 2):
        gid = (r.get("Poseidon_ID") or "").strip()
        if not gid or gid.lower() in MISSING_TOKENS:
            raise ValueError(f"{janno_path} row {row_no}: invalid Poseidon_ID {gid!r}")
        if gid in all_pids:
            raise ValueError(f"{janno_path} row {row_no}: duplicate Poseidon_ID {gid!r}")
        all_pids.add(gid)

        if args.master_id_column == "auto":
            cand = clean_val(r.get("Individual_ID"))
            if cand is None:
                alts = split_tokens(r.get("Alternative_IDs"))
                cand = alts[0] if len(alts) == 1 else gid
        else:
            if args.master_id_column not in fieldnames:
                raise ValueError(f"--master-id-column {args.master_id_column!r} not in {janno_path}")
            cand = clean_val(r.get(args.master_id_column)) or gid
        cand_mids.append(cand)
        cand_mid_counts[cand] += 1

    tree_branches = load_trees(args.trees) if args.trees is not None else None
    cat_index = load_catalog_index(args.catalog) if args.catalog is not None else None

    roster_rows: list[dict[str, str]] = []
    excluded_rows: list[dict[str, str]] = []
    relation_rows: list[dict[str, str]] = []
    seen_relations: set[tuple[str, str, str, str]] = set()
    identity_rows: list[dict[str, str]] = []
    lineage_rows: list[dict[str, str]] = []
    audit_counts: Counter[str] = Counter()

    for r, cand_mid in zip(raw_rows, cand_mids):
        gid = r["Poseidon_ID"].strip()
        flags: list[str] = []
        if cand_mid_counts[cand_mid] > 1 and cand_mid != gid:
            mid = gid
            flags.append(f"shared_master_id_candidate:{cand_mid}")
            audit_counts["shared_master_id_fallback"] += 1
        else:
            mid = cand_mid

        sex_raw = clean_val(r.get("Genetic_Sex")) or "U"
        if sex_raw in VALID_SEX:
            sex = sex_raw
        else:
            sex = "U"
            flags.append(f"unexpected_sex:{sex_raw}")
            audit_counts["unexpected_sex"] += 1

        snps_i = parse_int_or_none(r.get("Nr_SNPs"))
        snps_str = "" if snps_i is None else str(snps_i)
        if snps_i is None:
            flags.append("missing_nr_snps")
            audit_counts["missing_nr_snps"] += 1

        early = parse_int_or_none(r.get("Date_BC_AD_Start"))
        late = parse_int_or_none(r.get("Date_BC_AD_Stop"))
        median = parse_float_or_none(r.get("Date_BC_AD_Median"))
        c14_bp = clean_val(r.get("Date_C14_Uncal_BP")) or ""
        c14_err = clean_val(r.get("Date_C14_Uncal_BP_Err")) or ""
        c14_lab = clean_val(r.get("Date_C14_Labnr")) or ""
        date_type = clean_val(r.get("Date_Type")) or ""
        date_note = clean_val(r.get("Date_Note")) or ""

        if early is not None and late is not None:
            if early > late:
                flags.append(f"inverted_date_bounds:{early}>{late}")
                audit_counts["inverted_date_bounds"] += 1
            if median is None:
                median = 0.5 * (early + late)
        else:
            if c14_bp:
                flags.append("missing_calibrated_dates")
                audit_counts["missing_calibrated_dates"] += 1
            else:
                flags.append("missing_dates")
                audit_counts["missing_dates"] += 1

        udg = clean_val(r.get("UDG")) or ""
        udg_tokens = [t.lower() for t in split_tokens(udg)]
        tv_only = 1 if "minus" in udg_tokens else 0
        if tv_only:
            flags.append("udg_minus_tv_only")
            audit_counts["udg_minus_profiles"] += 1
        elif "mixed" in udg_tokens:
            flags.append("udg_mixed")
            audit_counts["udg_mixed_profiles"] += 1
        elif not udg_tokens:
            flags.append("udg_missing")
            audit_counts["udg_missing_profiles"] += 1

        lib_built = clean_val(r.get("Library_Built")) or ""
        if lib_built and udg:
            lib_type = f"{lib_built}.{udg}"
        else:
            lib_type = lib_built or udg

        ploidy = (clean_val(r.get("Genotype_Ploidy")) or "").lower()
        if ploidy == "diploid":
            flags.append("diploid_ploidy")
            audit_counts["diploid_profiles"] += 1

        contam_summary, contam_flags = audit_contamination(
            r.get("Contamination"), r.get("Contamination_Meas"), sex, args.contam_threshold
        )
        if contam_flags:
            flags.extend(contam_flags)
            audit_counts["contamination_warnings"] += 1

        y_raw = clean_val(r.get(y_col)) if y_col else None
        mt_raw = clean_val(r.get("MT_Haplogroup"))
        if sex == "F" and y_raw is not None and y_raw.lower() not in ("n/a (female)",):
            flags.append(f"female_has_y_call:{y_raw}")
            audit_counts["female_has_y_call"] += 1

        y_status, y_clean, y_note = classify_lineage("Y", y_raw, tree_branches["Y"] if tree_branches else None)
        mt_status, mt_clean, mt_note = classify_lineage("mt", mt_raw, tree_branches["mt"] if tree_branches else None)
        if sex != "F" and y_status in ("provisional", "multi_branch"):
            flags.append(f"y_{y_status}")
        if mt_status in ("provisional", "multi_branch"):
            flags.append(f"mt_{mt_status}")

        if args.trees is not None:
            if sex != "F" or y_raw is not None:
                lineage_rows.append(dict(
                    genetic_id=gid, sex=sex, system="Y", source_col=y_col or "missing",
                    raw_label=y_raw or "", status=y_status, note=y_note,
                ))
                audit_counts[f"lint_Y_{y_status}"] += 1
            lineage_rows.append(dict(
                genetic_id=gid, sex=sex, system="mt", source_col="MT_Haplogroup",
                raw_label=mt_raw or "", status=mt_status, note=mt_note,
            ))
            audit_counts[f"lint_mt_{mt_status}"] += 1

        # Relations
        rel_targets = split_parallel(r.get("Relation_To"))
        rel_degrees = split_parallel(r.get("Relation_Degree"))
        rel_types = split_parallel(r.get("Relation_Type"))
        if rel_targets:
            if len(rel_degrees) == 1 and len(rel_targets) > 1:
                rel_degrees = rel_degrees * len(rel_targets)
            if len(rel_types) == 1 and len(rel_targets) > 1:
                rel_types = rel_types * len(rel_targets)
            for idx, tgt in enumerate(rel_targets):
                if tgt is None:
                    continue
                deg = rel_degrees[idx] if idx < len(rel_degrees) and rel_degrees[idx] else ""
                rtype = rel_types[idx] if idx < len(rel_types) and rel_types[idx] else ""
                a, b = sorted((gid, tgt))
                dedup_key = (a, b, deg.lower(), rtype.lower())
                if dedup_key not in seen_relations:
                    seen_relations.add(dedup_key)
                    relation_rows.append(dict(
                        a=a, b=b, reported_from=gid, reported_to=tgt,
                        degree=deg, relation_type=rtype,
                        target_in_package="1" if tgt in all_pids else "0",
                    ))

        site = clean_val(r.get("Site")) or clean_val(r.get("Location")) or ""
        location = clean_val(r.get("Location")) or ""
        country = clean_val(r.get("Country")) or ""
        skel = clean_val(r.get("Collection_ID")) or clean_val(r.get("Individual_ID")) or ""
        alts = split_tokens(r.get("Alternative_IDs"))
        lat = clean_val(r.get("Latitude")) or ""
        lon = clean_val(r.get("Longitude")) or ""

        entry = dict(
            genetic_id=gid,
            master_id=mid,
            role="PRIMARY",
            source_dataset=pkg_title,
            poseidon_version=poseidon_ver,
            package_version=pkg_ver,
            sex=sex,
            group=clean_val(r.get("Group_Name")) or "",
            alternative_ids=";".join(alts),
            skeletal_code=skel,
            country=country,
            location=location,
            site=site,
            lat=lat,
            lon=lon,
            date_type=date_type,
            early="" if early is None else str(early),
            late="" if late is None else str(late),
            mean_ce="" if median is None else f"{median:.1f}",
            c14_uncal_bp=c14_bp,
            c14_err=c14_err,
            c14_labnr=c14_lab,
            date_note=date_note,
            assay=clean_val(r.get("Capture_Type")) or "",
            udg=udg,
            library_built=lib_built,
            library_type=lib_type,
            ploidy=ploidy,
            source_material=(clean_val(r.get(mat_col)) or "") if mat_col else "",
            snps_1240k=snps_str,
            tv_only_guard=str(tv_only),
            y=y_clean if y_status != "missing" else "",
            y_source_col=y_col,
            mt=mt_clean if mt_status != "missing" else "",
            contam_summary=contam_summary,
            qc_flags=";".join(flags),
            accessions=clean_val(r.get("Genetic_Source_Accession_IDs")) or "",
            publication=clean_val(r.get("Publication")) or "",
        )

        # Pre-flight catalog overlap audit
        if cat_index is not None:
            matches: list[tuple[str, str]] = []
            if gid in cat_index["by_id"]:
                matches.append(("exact_id_match", gid))
            stem_hits = cat_index["by_stem"].get(strip_aadr_suffix(gid).lower(), set()) - {gid}
            for h in sorted(stem_hits):
                matches.append(("stem_id_match", h))
            for alias in alts + ([mid] if mid != gid else []):
                a_low = alias.lower()
                for h in sorted(cat_index["by_master"].get(a_low, set()) | cat_index["by_stem"].get(strip_aadr_suffix(alias).lower(), set())):
                    matches.append(("alias_or_master_match", h))
            p_site_keys = site_keys(site)
            nskel = normalize_token(skel)
            if p_site_keys and len(nskel) >= 3:
                for sk in p_site_keys:
                    for h in sorted(cat_index["by_site_skel"].get((sk, nskel), set())):
                        matches.append(("site_skeletal_match", h))
            overlap_ids: set[str] = set()
            for sk in p_site_keys:
                for h, c_ce in cat_index["by_site"].get(sk, ()):
                    if median is None or c_ce is None or abs(median - c_ce) <= 150.0:
                        overlap_ids.add(h)
            site_date_overlaps = len(overlap_ids)

            # Deduplicate match pairs preserving strongest match type
            seen_m: set[tuple[str, str]] = set()
            for mtype, cat_id in matches:
                if (mtype, cat_id) in seen_m:
                    continue
                seen_m.add((mtype, cat_id))
                cinfo = cat_index["by_id"][cat_id]
                identity_rows.append(dict(
                    poseidon_id=gid,
                    master_id=mid,
                    match_type=mtype,
                    catalog_id=cat_id,
                    catalog_networks=cinfo["networks"],
                    poseidon_site=site,
                    catalog_site=cinfo["site"],
                    site_date_overlap_count=str(site_date_overlaps),
                ))
                audit_counts[f"catalog_{mtype}"] += 1
            if not seen_m and site_date_overlaps > 0:
                identity_rows.append(dict(
                    poseidon_id=gid,
                    master_id=mid,
                    match_type="site_date_overlap_only",
                    catalog_id="",
                    catalog_networks="",
                    poseidon_site=site,
                    catalog_site="",
                    site_date_overlap_count=str(site_date_overlaps),
                ))
                audit_counts["catalog_site_date_overlap_only"] += 1

        if args.min_snps > 0 and (snps_i is None or snps_i < args.min_snps):
            reason = "missing_nr_snps" if snps_i is None else f"nr_snps<{args.min_snps}({snps_i})"
            excluded_rows.append(dict(genetic_id=gid, master_id=mid, snps_1240k=snps_str, reason=reason))
            audit_counts["excluded_min_snps"] += 1
        else:
            roster_rows.append(entry)

    if not roster_rows:
        raise ValueError(f"Zero profiles remained after filtering (min_snps={args.min_snps})")

    args.out.mkdir(parents=True, exist_ok=True)
    roster_fields = list(roster_rows[0].keys())
    write_tsv(args.out / "roster.tsv", roster_fields, roster_rows)
    write_tsv(args.out / "excluded.tsv", ["genetic_id", "master_id", "snps_1240k", "reason"], excluded_rows)
    write_tsv(
        args.out / "relations.tsv",
        ["a", "b", "reported_from", "reported_to", "degree", "relation_type", "target_in_package"],
        relation_rows,
    )

    ssf_rows: list[dict[str, str]] = []
    if ssf_path is not None:
        ssf_rows = parse_ssf(ssf_path)
        ssf_fields = [
            "poseidon_id", "run_accession", "study_accession", "sample_accession",
            "secondary_sample_accession", "library_name", "library_layout", "library_strategy",
            "udg", "library_built", "read_count", "submitted_ftp", "submitted_md5",
            "fastq_ftp", "fastq_bytes", "fastq_md5",
        ]
        write_tsv(args.out / "sequencing_runs.tsv", ssf_fields, ssf_rows)

    if args.catalog is not None:
        write_tsv(
            args.out / "identity_audit.tsv",
            [
                "poseidon_id", "master_id", "match_type", "catalog_id",
                "catalog_networks", "poseidon_site", "catalog_site", "site_date_overlap_count",
            ],
            identity_rows,
        )

    if args.trees is not None:
        write_tsv(
            args.out / "lineage_lint.tsv",
            ["genetic_id", "sex", "system", "source_col", "raw_label", "status", "note"],
            lineage_rows,
        )

    manifest_rows = list(file_manifest)
    meta_pairs = [
        ("title", pkg_title),
        ("poseidon_version", poseidon_ver),
        ("package_version", pkg_ver),
        ("last_modified", meta.get("lastModified") or ""),
        ("genotype_format", gdata.get("format") or ""),
        ("snp_set", gdata.get("snpSet") or ""),
        ("dois", ";".join(dois)),
        ("y_source_col", y_col),
        ("total_janno_rows", str(len(raw_rows))),
        ("retained_roster_rows", str(len(roster_rows))),
        ("excluded_rows", str(len(excluded_rows))),
        ("relations_rows", str(len(relation_rows))),
        ("ssf_run_rows", str(len(ssf_rows))),
    ]
    for k, v in meta_pairs:
        manifest_rows.append(dict(kind="meta", name=k, value=v, size_bytes="", md5="", md5_status="", sha256=""))
    for k, v in sorted(audit_counts.items()):
        manifest_rows.append(dict(kind="audit", name=k, value=str(v), size_bytes="", md5="", md5_status="", sha256=""))
    write_tsv(
        args.out / "poseidon_manifest.tsv",
        ["kind", "name", "value", "size_bytes", "md5", "md5_status", "sha256"],
        manifest_rows,
    )

    hint = ""
    gfmt = (gdata.get("format") or "").upper()
    gfile = gdata.get("genoFile")
    if gfmt in ("PLINK", "EIGENSTRAT") and gfile:
        flag = "--plink" if gfmt == "PLINK" else "--eigenstrat"
        prefix = (pkg_dir / gfile).with_suffix("")
        het_hint = " --het-policy <missing|pseudo-haploid|keep>" if audit_counts["diploid_profiles"] else ""
        hint = f" | next: pack_panel.py {flag} {prefix} --roster {args.out / 'roster.tsv'}{het_hint}"

    print(
        f"Prepared Poseidon roster for {pkg_title}: retained={len(roster_rows)}/{len(raw_rows)}, "
        f"excluded={len(excluded_rows)}, relations={len(relation_rows)}, ssf_runs={len(ssf_rows)}, "
        f"udg_minus={audit_counts['udg_minus_profiles']}, contam_warn={audit_counts['contamination_warnings']}{hint}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
