from __future__ import annotations

import csv
import os
from dataclasses import dataclass
from itertools import product
from pathlib import Path

import pysam


VALID_CHROMS = (
    {f"chr{i}" for i in range(1, 23)}
    | {"chrX", "chrY", "chrM"}
    | {str(i) for i in range(1, 23)}
    | {"X", "Y", "MT", "M"}
)
COMPLEMENT = str.maketrans(
    "ACGTRYSWKMBDHVNacgtryswkmbdhvn",
    "TGCAYRSWMKVHDBNtgcayrswmkvhdbn",
)
FILTER_REASONS = (
    "unmapped",
    "secondary",
    "supplementary",
    "duplicate",
    "low_mapq",
    "noncanonical_contig",
    "missing_nm",
    "high_nm",
    "invalid_coordinates",
    "reference_boundary",
    "ambiguous_motif",
)


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def is_canonical_chrom(chrom: str | None) -> bool:
    return chrom in VALID_CHROMS


def canonical_kmers(k: int) -> list[str]:
    return ["".join(parts) for parts in product("ATCG", repeat=k)]


@dataclass
class ReferenceAccessor:
    fasta_path: str
    backend: str = "auto"

    def __post_init__(self) -> None:
        self._handle = None
        self._resolved_backend = None
        self._fallback_reason = None
        self._open()

    def _open(self) -> None:
        if self.backend not in {"auto", "pyfastx", "pysam"}:
            raise ValueError("backend must be one of: auto, pyfastx, pysam")

        if self.backend in {"auto", "pyfastx"}:
            try:
                import pyfastx

                self._handle = pyfastx.Fasta(self.fasta_path, build_index=True)
                self._resolved_backend = "pyfastx"
                return
            except Exception as exc:
                if self.backend == "pyfastx":
                    raise
                self._fallback_reason = str(exc)

        self._handle = pysam.FastaFile(self.fasta_path)
        self._resolved_backend = "pysam"

    @property
    def resolved_backend(self) -> str:
        return self._resolved_backend

    @property
    def fallback_reason(self) -> str | None:
        return self._fallback_reason

    @property
    def contig_lengths(self) -> dict[str, int]:
        if self._resolved_backend == "pyfastx":
            return {name: len(self._handle[name]) for name in self._handle.keys()}
        return dict(zip(self._handle.references, self._handle.lengths))

    def fetch(self, chrom: str, start0: int, end0: int) -> str:
        if start0 < 0 or end0 <= start0:
            return ""

        if self._resolved_backend == "pyfastx":
            try:
                return str(self._handle[chrom][start0:end0]).upper()
            except Exception as exc:
                raise RuntimeError(
                    f"Failed to fetch reference interval {chrom}:{start0}-{end0}"
                ) from exc

        try:
            return self._handle.fetch(chrom, start0, end0).upper()
        except Exception as exc:
            raise RuntimeError(
                f"Failed to fetch reference interval {chrom}:{start0}-{end0}"
            ) from exc

    def close(self) -> None:
        if self._resolved_backend == "pysam" and self._handle is not None:
            self._handle.close()


def validate_reference_compatibility(
    bam_file: pysam.AlignmentFile,
    reference: ReferenceAccessor,
    canonical_only: bool,
) -> None:
    bam_lengths = dict(zip(bam_file.references, bam_file.lengths))
    if canonical_only:
        bam_lengths = {
            chrom: length for chrom, length in bam_lengths.items() if is_canonical_chrom(chrom)
        }
    if not bam_lengths:
        raise ValueError("BAM header contains no chromosomes accepted by the current filters")

    reference_lengths = reference.contig_lengths
    missing = sorted(set(bam_lengths) - set(reference_lengths))
    if missing:
        preview = ", ".join(missing[:8])
        raise ValueError(f"BAM contigs missing from FASTA: {preview}")
    mismatched = sorted(
        chrom
        for chrom, length in bam_lengths.items()
        if reference_lengths[chrom] != length
    )
    if mismatched:
        preview = ", ".join(
            f"{chrom} (BAM={bam_lengths[chrom]}, FASTA={reference_lengths[chrom]})"
            for chrom in mismatched[:8]
        )
        raise ValueError(f"BAM/FASTA contig length mismatch: {preview}")


def read_passes_filters(
    read: pysam.AlignedSegment,
    min_mapq: int,
    max_nm: int | None,
    keep_duplicates: bool,
    canonical_only: bool,
) -> bool:
    return (
        read_filter_reason(
            read,
            min_mapq=min_mapq,
            max_nm=max_nm,
            keep_duplicates=keep_duplicates,
            canonical_only=canonical_only,
        )
        is None
    )


def read_filter_reason(
    read: pysam.AlignedSegment,
    min_mapq: int,
    max_nm: int | None,
    keep_duplicates: bool,
    canonical_only: bool,
) -> str | None:
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        if read.is_unmapped:
            return "unmapped"
        if read.is_secondary:
            return "secondary"
        return "supplementary"
    if not keep_duplicates and read.is_duplicate:
        return "duplicate"
    if read.mapping_quality < min_mapq:
        return "low_mapq"
    if canonical_only and not is_canonical_chrom(read.reference_name):
        return "noncanonical_contig"
    if max_nm is not None:
        try:
            nm = read.get_tag("NM")
        except KeyError:
            return "missing_nm"
        if nm > max_nm:
            return "high_nm"
    return None


def _motif_from_read(
    read: pysam.AlignedSegment,
    reference: ReferenceAccessor,
    k: int,
) -> str | None:
    motif, _ = _motif_from_read_with_reason(read, reference, k)
    return motif


def _motif_from_read_with_reason(
    read: pysam.AlignedSegment,
    reference: ReferenceAccessor,
    k: int,
) -> tuple[str | None, str | None]:
    chrom = read.reference_name
    start0 = read.reference_start
    end0 = read.reference_end

    if chrom is None or start0 is None or end0 is None:
        return None, "invalid_coordinates"

    if read.is_reverse:
        motif = revcomp(reference.fetch(chrom, end0 - k, end0))
    else:
        motif = reference.fetch(chrom, start0, start0 + k)

    if len(motif) != k:
        return None, "reference_boundary"
    if set(motif) - set("ATCG"):
        return None, "ambiguous_motif"
    return motif, None


def count_end_motifs(
    bam_path: str,
    fasta_path: str,
    k: int = 4,
    min_mapq: int = 20,
    max_nm: int | None = 2,
    keep_duplicates: bool = False,
    canonical_only: bool = True,
    ignore_truncation: bool = False,
    limit: int | None = None,
    reference_backend: str = "auto",
) -> tuple[list[str], list[int], dict]:
    if not 1 <= k <= 8:
        raise ValueError("k must be between 1 and 8")
    if not 0 <= min_mapq <= 255:
        raise ValueError("min_mapq must be between 0 and 255")
    if max_nm is not None and max_nm < 0:
        raise ValueError("max_nm must be >= 0 or None")
    if limit is not None and limit < 1:
        raise ValueError("limit must be >= 1 or None")
    motif_order = canonical_kmers(k)
    motif_to_idx = {motif: idx for idx, motif in enumerate(motif_order)}
    counts = [0] * len(motif_order)
    total_reads = 0
    motif_records = 0
    reads_passing_filters = 0
    filter_counts = {reason: 0 for reason in FILTER_REASONS}

    reference = ReferenceAccessor(fasta_path, backend=reference_backend)
    try:
        with pysam.AlignmentFile(
            bam_path,
            "rb",
            ignore_truncation=ignore_truncation,
        ) as bam_file:
            validate_reference_compatibility(bam_file, reference, canonical_only)
            for read in bam_file.fetch(until_eof=True):
                total_reads += 1
                filter_reason = read_filter_reason(
                    read=read,
                    min_mapq=min_mapq,
                    max_nm=max_nm,
                    keep_duplicates=keep_duplicates,
                    canonical_only=canonical_only,
                )
                if filter_reason is not None:
                    filter_counts[filter_reason] += 1
                    continue
                reads_passing_filters += 1

                motif, motif_reason = _motif_from_read_with_reason(
                    read=read, reference=reference, k=k
                )
                if motif is None:
                    if motif_reason is None:
                        raise RuntimeError("Motif extraction failed without a reason")
                    filter_counts[motif_reason] += 1
                    continue

                counts[motif_to_idx[motif]] += 1
                motif_records += 1
                if limit is not None and motif_records >= limit:
                    break
    finally:
        reference.close()
    stats = {
        "bam_path": bam_path,
        "fasta_path": fasta_path,
        "k": k,
        "total_reads_seen": total_reads,
        "reads_passing_filters": reads_passing_filters,
        "motif_records": motif_records,
        "filter_counts": filter_counts,
        "reference_backend": reference.resolved_backend,
        "reference_fallback_reason": reference.fallback_reason,
    }
    return motif_order, counts, stats


def write_frequency_table_from_counts(
    motif_order: list[str],
    counts: list[int],
    out_path: str | Path,
) -> Path:
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    total = sum(counts)
    tmp_path = out_path.with_name(f".{out_path.name}.{os.getpid()}.tmp")
    try:
        with tmp_path.open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["motif", "count", "freq"])
            for motif, count in zip(motif_order, counts):
                freq = (count / total) if total else 0.0
                writer.writerow([motif, count, freq])
        tmp_path.replace(out_path)
    finally:
        tmp_path.unlink(missing_ok=True)
    return out_path


def stream_end_motifs_to_tsv(
    bam_path: str,
    fasta_path: str,
    motif_out_path: str | Path,
    freq_out_path: str | Path,
    k: int = 4,
    min_mapq: int = 20,
    max_nm: int | None = 2,
    keep_duplicates: bool = False,
    canonical_only: bool = True,
    ignore_truncation: bool = False,
    limit: int | None = None,
    reference_backend: str = "auto",
) -> dict:
    motif_order = canonical_kmers(k)
    counts = {motif: 0 for motif in motif_order}
    total_reads = 0
    motif_records = 0

    motif_out_path = Path(motif_out_path)
    freq_out_path = Path(freq_out_path)
    motif_out_path.parent.mkdir(parents=True, exist_ok=True)
    freq_out_path.parent.mkdir(parents=True, exist_ok=True)
    motif_tmp_path = motif_out_path.with_name(
        f".{motif_out_path.name}.{os.getpid()}.tmp"
    )

    reference = ReferenceAccessor(fasta_path, backend=reference_backend)
    try:
        with pysam.AlignmentFile(
            bam_path,
            "rb",
            ignore_truncation=ignore_truncation,
        ) as bam_file, motif_tmp_path.open("w", newline="") as motif_handle:
            validate_reference_compatibility(bam_file, reference, canonical_only)
            writer = csv.writer(motif_handle, delimiter="\t")
            writer.writerow(
                [
                    "chrom",
                    "read_start0",
                    "read_end0",
                    "five_prime_strand",
                    "mapq",
                    "read_length",
                    "is_paired",
                    "motif",
                ]
            )

            for read in bam_file.fetch(until_eof=True):
                total_reads += 1
                if not read_passes_filters(
                    read=read,
                    min_mapq=min_mapq,
                    max_nm=max_nm,
                    keep_duplicates=keep_duplicates,
                    canonical_only=canonical_only,
                ):
                    continue

                motif = _motif_from_read(read=read, reference=reference, k=k)
                if motif is None:
                    continue

                writer.writerow(
                    [
                        read.reference_name,
                        read.reference_start,
                        read.reference_end,
                        "-" if read.is_reverse else "+",
                        read.mapping_quality,
                        read.query_length,
                        read.is_paired,
                        motif,
                    ]
                )
                counts[motif] += 1
                motif_records += 1
                if limit is not None and motif_records >= limit:
                    break
    except Exception:
        motif_tmp_path.unlink(missing_ok=True)
        raise
    finally:
        reference.close()
    try:
        write_frequency_table_from_counts(
            motif_order, [counts[m] for m in motif_order], freq_out_path
        )
        motif_tmp_path.replace(motif_out_path)
    finally:
        motif_tmp_path.unlink(missing_ok=True)
    return {
        "bam_path": bam_path,
        "fasta_path": fasta_path,
        "k": k,
        "total_reads_seen": total_reads,
        "motif_records": motif_records,
        "reference_backend": reference.resolved_backend,
        "reference_fallback_reason": reference.fallback_reason,
        "motif_out_path": str(motif_out_path),
        "freq_out_path": str(freq_out_path),
    }
