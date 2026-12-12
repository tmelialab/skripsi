import sys
import os
import re
import subprocess
from collections import defaultdict

# Parameter Dan Validasi Input
MIN_LEN = int(sys.argv[1])
MIN_COV = float(sys.argv[2])
MAX_DIV = float(sys.argv[3])
MIN_MAPQ = int(sys.argv[4])
MIN_IR_LEN = int(sys.argv[5])
MIN_IR_IDENTITY = float(sys.argv[6])

REF_SAMPLE = sys.argv[7]

separator = sys.argv.index("--")
samples = sys.argv[8:separator]
inputs = sys.argv[separator + 1:]

if not samples:
    sys.exit("ERROR: Daftar sampel kosong.")

if len(samples) != len(set(samples)):
    sys.exit("ERROR: Terdapat ID sampel duplikat.")

if REF_SAMPLE not in samples:
    sys.exit(
        f"ERROR: Sampel referensi {REF_SAMPLE} tidak ditemukan "
        "dalam daftar sampel."
    )

if MIN_LEN <= 0:
    sys.exit("ERROR: min_align_length harus lebih besar dari nol.")

if not 0 <= MIN_COV <= 100:
    sys.exit("ERROR: min_query_coverage harus berada pada rentang 0-100.")

if not 0 <= MAX_DIV <= 100:
    sys.exit("ERROR: max_divergence harus berada pada rentang 0-100.")

if MIN_MAPQ < 0:
    sys.exit("ERROR: min_mapq tidak boleh negatif.")

query_samples = [s for s in samples if s != REF_SAMPLE]

n_assemblies = len(samples)
n_pafs = len(query_samples)

if len(inputs) != n_assemblies + n_pafs:
    sys.exit(
        "ERROR: Jumlah input FASTA dan PAF tidak sesuai dengan "
        "jumlah sampel."
    )

assembly_files = inputs[:n_assemblies]
paf_files = inputs[n_assemblies:]


# Membaca, menulis, dan mengubah orientasi sekuen FASTA.
def read_fasta(filename):
    records = []
    name = None
    chunks = []

    with open(filename) as handle:
        for line in handle:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks).upper()))

                name = line[1:].split()[0]
                chunks = []
            else:
                if name is None:
                    raise ValueError(
                        f"Format FASTA tidak valid: {filename}"
                    )

                chunks.append(line)

    if name is not None:
        records.append((name, "".join(chunks).upper()))

    if not records:
        raise ValueError(f"FASTA kosong: {filename}")

    names = [name for name, _ in records]

    if len(names) != len(set(names)):
        raise ValueError(
            f"Header FASTA duplikat dalam {filename}."
        )

    for name, sequence in records:
        if not sequence:
            raise ValueError(
                f"Sekuens kosong pada record {name} di {filename}."
            )

        invalid = set(sequence) - set("ACGTRYSWKMBDHVN-")

        if invalid:
            raise ValueError(
                f"Karakter sekuens tidak dikenal pada {filename}: "
                f"{sorted(invalid)}"
            )

    return records


def write_fasta_record(handle, name, sequence):
    handle.write(f">{name}\n")

    for start in range(0, len(sequence), 80):
        handle.write(sequence[start:start + 80] + "\n")


def reverse_complement(sequence):
    table = str.maketrans(
        "ACGTRYSWKMBDHVNacgtryswkmbdhvn",
        "TGCAYRSWMKVHDBNtgcayrswmkvhdbn"
    )

    return sequence.translate(table)[::-1].upper()

# Memastikan setiap file FASTA/PAF terhubung ke sampel yang benar.
def map_files_to_samples(files, expected_samples, kind):
    result = {}

    for filename in files:
        basename = os.path.basename(filename)

        if kind == "assembly":
            candidates = [
                sample for sample in expected_samples
                if basename == f"{sample}_plastome.fasta"
                or basename == f"{sample}.fasta"
                or basename == f"{sample}.fa"
            ]
        else:
            candidates = [
                sample for sample in expected_samples
                if basename == f"{sample}.paf"
            ]

        if len(candidates) != 1:
            raise ValueError(
                f"Tidak dapat menentukan sampel untuk file {kind}: "
                f"{basename}. Kandidat: {candidates}"
            )

        sample = candidates[0]

        if sample in result:
            raise ValueError(
                f"File {kind} duplikat untuk sampel {sample}."
            )

        result[sample] = filename

    missing = set(expected_samples) - set(result)

    if missing:
        raise ValueError(
            f"File {kind} tidak ditemukan untuk sampel: "
            + ", ".join(sorted(missing))
        )

    return result


assembly_by_sample = map_files_to_samples(
    assembly_files, samples, "assembly"
)

paf_by_sample = map_files_to_samples(
    paf_files, query_samples, "paf"
)

records_by_sample = {
    sample: read_fasta(assembly_by_sample[sample])
    for sample in samples
}

# Pembacaan hasil alignment, Mengambil koordinat query-target, strand, MAPQ, dan tag cs/de/dv.
def parse_paf(filename):
    rows_by_contig = defaultdict(list)

    with open(filename) as handle:
        for line_number, line in enumerate(handle, 1):
            fields = line.rstrip("\n").split("\t")

            if len(fields) < 12:
                raise ValueError(
                    f"Format PAF tidak valid: {filename}, "
                    f"baris {line_number}."
                )

            tags = {}

            for field in fields[12:]:
                parts = field.split(":", 2)

                if len(parts) == 3:
                    tags[parts[0]] = parts[2]

            try:
                row = {
                    "qname": fields[0],
                    "qlen": int(fields[1]),
                    "qs": int(fields[2]),
                    "qe": int(fields[3]),
                    "strand": fields[4],
                    "tname": fields[5],
                    "tlen": int(fields[6]),
                    "ts": int(fields[7]),
                    "te": int(fields[8]),
                    "matches": int(fields[9]),
                    "block": int(fields[10]),
                    "mapq": int(fields[11]),
                    "cs": tags.get("cs"),
                    "type": tags.get("tp", "P")
                }
            except ValueError as exc:
                raise ValueError(
                    f"Nilai PAF tidak valid: {filename}, "
                    f"baris {line_number}."
                ) from exc

            if row["strand"] not in ("+", "-"):
                continue

            if (
                row["qlen"] <= 0
                or row["block"] <= 0
                or row["qe"] <= row["qs"]
                or row["te"] <= row["ts"]
            ):
                continue

            divergence = tags.get("de", tags.get("dv"))

            if divergence is not None:
                try:
                    row["divergence"] = float(divergence) * 100.0
                except ValueError:
                    row["divergence"] = (
                        100.0
                        * (row["block"] - row["matches"])
                        / row["block"]
                    )
            else:
                row["divergence"] = (
                    100.0
                    * (row["block"] - row["matches"])
                    / row["block"]
                )

            rows_by_contig[row["qname"]].append(row)

    return rows_by_contig

# 5. FUNGSI PENDUKUNG ALIGNMENT DAN cs TAG
def union_length(intervals):
    if not intervals:
        return 0

    intervals = sorted(intervals)
    start, end = intervals[0]
    total = 0

    for next_start, next_end in intervals[1:]:
        if next_start <= end:
            end = max(end, next_end)
        else:
            total += end - start
            start, end = next_start, next_end

    return total + end - start


def overlap_length(interval, regions):
    start, end = interval

    return sum(
        max(0, min(end, region_end) - max(start, region_start))
        for region_start, region_end in regions
    )

def parse_cs(cs):
    pattern = re.compile(
        r":[0-9]+"
        r"|\*[A-Za-z]{2}"
        r"|\+[A-Za-z]+"
        r"|-[A-Za-z]+"
        r"|\~[A-Za-z]{2}[0-9]+[A-Za-z]{2}"
        r"|=[A-Za-z]+"
    )

    tokens = pattern.findall(cs)

    if "".join(tokens) != cs:
        raise ValueError("Operasi cs tidak dikenali.")

    return tokens

# Setiap alignment yang lolos filter dipetakan ke posisi referensi.
def project_contig(sequence, rows, ref_length):
    bases = [None] * ref_length
    qualities = [-1] * ref_length
    insertions = defaultdict(list)
    conflicts = set()
    covered_positions = set()
    diagnostics = defaultdict(int)

    sorted_rows = sorted(
        rows,
        key=lambda row: (
            row["mapq"],
            row["block"],
            row["qe"] - row["qs"]
        ),
        reverse=True
    )

    for row in sorted_rows:
        if row["mapq"] < MIN_MAPQ:
            diagnostics["low_mapq"] += 1
            continue

        if row["te"] - row["ts"] < MIN_LEN:
            diagnostics["short_alignment"] += 1
            continue

        if row["divergence"] > MAX_DIV:
            diagnostics["high_divergence"] += 1
            continue

        cs = row["cs"]

        if not cs:
            diagnostics["missing_cs"] += 1
            continue

        oriented = sequence[row["qs"]:row["qe"]]

        if row["strand"] == "-":
            oriented = reverse_complement(oriented)

        try:
            tokens = parse_cs(cs)
        except ValueError:
            diagnostics["invalid_cs"] += 1
            continue

        qpos = 0
        tpos = row["ts"]
        local_bases = {}
        local_insertions = defaultdict(list)
        valid = True

        for token in tokens:

            if token.startswith(":") or token.startswith("="):
                if token.startswith(":"):
                    length = int(token[1:])
                    match_sequence = None
                else:
                    match_sequence = token[1:].upper()
                    length = len(match_sequence)

                if qpos + length > len(oriented):
                    valid = False
                    break

                for i in range(length):
                    if not 0 <= tpos < ref_length:
                        valid = False
                        break

                    base = (
                        oriented[qpos]
                        if match_sequence is None
                        else match_sequence[i]
                    )

                    local_bases[tpos] = base.upper()
                    qpos += 1
                    tpos += 1

                if not valid:
                    break

            elif token.startswith("*"):
                if qpos >= len(oriented) or tpos >= ref_length:
                    valid = False
                    break

                # Format cs untuk substitusi: *<ref><query>
                local_bases[tpos] = token[2].upper()
                qpos += 1
                tpos += 1

            elif token.startswith("+"):
                inserted = token[1:].upper()

                if qpos + len(inserted) > len(oriented):
                    valid = False
                    break

                local_insertions[tpos].append(inserted)
                qpos += len(inserted)

            elif token.startswith("-"):
                deleted = token[1:]

                for _ in deleted:
                    if not 0 <= tpos < ref_length:
                        valid = False
                        break

                    local_bases[tpos] = "-"
                    tpos += 1

                if not valid:
                    break

            elif token.startswith("~"):
                valid = False
                diagnostics["splice_operation"] += 1
                break

        if not valid:
            diagnostics["invalid_operation"] += 1
            continue

        if qpos != len(oriented) or tpos != row["te"]:
            diagnostics["coordinate_mismatch"] += 1
            continue

        for pos, base in local_bases.items():
            covered_positions.add(pos)

            if bases[pos] is not None and bases[pos] != base:
                conflicts.add(pos)

            if row["mapq"] > qualities[pos]:
                bases[pos] = base
                qualities[pos] = row["mapq"]

        for boundary, values in local_insertions.items():
            insertions[boundary].extend(values)

    for pos in conflicts:
        bases[pos] = "N"

    return (
        bases,
        insertions,
        conflicts,
        covered_positions,
        diagnostics
    )

# Pembentukan Sekuens Hasil Proyeksi
def make_projected_sequence(bases, insertions):
    parts = []

    for pos, base in enumerate(bases):
        if pos in insertions:
            values = insertions[pos]

            if len(set(values)) == 1:
                parts.append(values[0])
            else:
                parts.append("N" * max(map(len, values)))

        parts.append("N" if base is None else base)

    if len(bases) in insertions:
        values = insertions[len(bases)]

        if len(set(values)) == 1:
            parts.append(values[0])
        else:
            parts.append("N" * max(map(len, values)))

    return "".join(parts)


# Deteksi Kandidat IR Dan Wilayah SSC
def detect_ssc(reference, label):

    safe_label = re.sub(r"[^A-Za-z0-9_.-]", "_", label)
    fasta_path = f"{safe_label}_self.fasta"
    blast_path = f"{safe_label}_self_blast.tsv"

    with open(fasta_path, "w") as handle:
        write_fasta_record(handle, "reference", reference)

    subprocess.run(
        [
            "blastn",
            "-task", "blastn",
            "-dust", "no",
            "-query", fasta_path,
            "-subject", fasta_path,
            "-evalue", "1e-10",
            "-max_hsps", "1000",
            "-outfmt",
            "6 qstart qend sstart send length pident bitscore",
            "-out", blast_path
        ],
        check=True
    )

    candidates = []

    with open(blast_path) as handle:
        for line in handle:
            fields = line.split()

            if len(fields) < 7:
                continue

            qs, qe, ss, se, length = map(int, fields[:5])
            identity = float(fields[5])
            bitscore = float(fields[6])

            if ss <= se:
                continue

            if length < MIN_IR_LEN or identity < MIN_IR_IDENTITY:
                continue

            first = (min(qs, qe) - 1, max(qs, qe))
            second = (min(ss, se) - 1, max(ss, se))

            if max(first[0], second[0]) < min(first[1], second[1]):
                continue

            candidates.append({
                "length": length,
                "identity": identity,
                "bitscore": bitscore,
                "intervals": [first, second]
            })

    if not candidates:
        return None

    candidates.sort(
        key=lambda item: (
            item["length"],
            item["identity"],
            item["bitscore"]
        ),
        reverse=True
    )

    n = len(reference)

    for candidate in candidates:
        first, second = sorted(
            candidate["intervals"],
            key=lambda interval: interval[0]
        )

        gap_inside = second[0] - first[1]
        gap_wrap = (n - second[1]) + first[0]

        if gap_inside <= 0 or gap_wrap <= 0:
            continue

        if gap_inside <= gap_wrap:
            ssc_parts = [(first[1], second[0])]
            ssc_length = gap_inside
            lsc_length = gap_wrap
        else:
            ssc_parts = [
                (second[1], n),
                (0, first[0])
            ]
            ssc_length = gap_wrap
            lsc_length = gap_inside

        if ssc_length <= 0 or lsc_length <= ssc_length:
            continue

        return {
            "ir_length": candidate["length"],
            "ir_identity": candidate["identity"],
            "ssc_parts": ssc_parts,
            "ssc_length": ssc_length,
            "lsc_length": lsc_length
        }

    return None

# Evaluasi Orientasi Relatif SSC
def evaluate_ssc_orientation(rows, ssc_parts):

    outside_forward = 0
    outside_reverse = 0
    ssc_forward = 0
    ssc_reverse = 0

    for row in rows:
        if row["mapq"] < MIN_MAPQ:
            continue

        if row["divergence"] > MAX_DIV:
            continue

        if row["te"] - row["ts"] < MIN_LEN:
            continue

        target_interval = (row["ts"], row["te"])

        ssc_bp = overlap_length(target_interval, ssc_parts)
        total_bp = row["te"] - row["ts"]
        outside_bp = max(0, total_bp - ssc_bp)

        if row["strand"] == "+":
            ssc_forward += ssc_bp
            outside_forward += outside_bp
        else:
            ssc_reverse += ssc_bp
            outside_reverse += outside_bp

    if ssc_forward + ssc_reverse == 0:
        return "AMBIGUOUS_NO_SSC_ALIGNMENT", (
            ssc_forward, ssc_reverse,
            outside_forward, outside_reverse
        )

    if outside_forward + outside_reverse == 0:
        return "AMBIGUOUS_NO_NON_SSC_ALIGNMENT", (
            ssc_forward, ssc_reverse,
            outside_forward, outside_reverse
        )

    ssc_strand = (
        "+" if ssc_forward > ssc_reverse
        else "-" if ssc_reverse > ssc_forward
        else "ambiguous"
    )

    outside_strand = (
        "+" if outside_forward > outside_reverse
        else "-" if outside_reverse > outside_forward
        else "ambiguous"
    )

    if ssc_strand == "ambiguous" or outside_strand == "ambiguous":
        status = "AMBIGUOUS_STRAND_SUPPORT"
    elif ssc_strand == outside_strand:
        status = "SSC_SAME_RELATIVE_ORIENTATION"
    else:
        status = "SSC_OPPOSITE_RELATIVE_ORIENTATION"

    return status, (
        ssc_forward, ssc_reverse,
        outside_forward, outside_reverse
    )

# PENETAPAN REFERENSI DAN DETEKSI SSC
reference_records = records_by_sample[REF_SAMPLE]

if len(reference_records) != 1:
    sys.exit(
        "ERROR: Assembly referensi harus berisi tepat satu record FASTA."
    )

reference_record_name, reference = reference_records[0]
reference_length = len(reference)

if reference_length == 0:
    sys.exit("ERROR: Sekuens referensi kosong.")

ssc_info = detect_ssc(reference, REF_SAMPLE)

ssc_report_rows = []

if ssc_info is None:
    ssc_parts = None
    ssc_report_rows.append([
        REF_SAMPLE,
        "NOT_DETECTED",
        "NA",
        "NA",
        "NA",
        "SSC_BOUNDARY_UNCERTAIN"
    ])
else:
    ssc_parts = ssc_info["ssc_parts"]

    parts_text = ";".join(
        f"{start}-{end}" for start, end in ssc_parts
    )

    ssc_report_rows.append([
        REF_SAMPLE,
        ssc_info["ir_length"],
        f"{ssc_info['ir_identity']:.3f}",
        parts_text,
        ssc_info["ssc_length"],
        "REFERENCE_CANDIDATE"
    ])

# 11. PENYARINGAN CONTIG SETIAP SAMPEL

filter_report = [[
    "sample",
    "contig",
    "contig_length",
    "aligned_query_bp",
    "query_coverage_pct",
    "weighted_divergence_pct",
    "best_MAPQ",
    "status"
]]

passed = {REF_SAMPLE: reference_records}
paf_rows = {}

for sample in query_samples:
    contigs = records_by_sample[sample]
    rows_by_contig = parse_paf(paf_by_sample[sample])

    accepted = []

    for contig_name, sequence in contigs:
        rows = rows_by_contig.get(contig_name, [])

        if not rows:
            filter_report.append([
                sample, contig_name, len(sequence),
                0, 0.0, 100.0, 0, "REJECT_NO_ALIGNMENT"
            ])
            continue

        eligible_rows = [
            row for row in rows
            if row["mapq"] >= MIN_MAPQ
            and row["te"] - row["ts"] >= MIN_LEN
            and row["divergence"] <= MAX_DIV
        ]

        aligned_length = union_length([
            (row["qs"], row["qe"])
            for row in eligible_rows
        ])

        coverage = (
            100.0 * aligned_length / len(sequence)
            if sequence else 0.0
        )

        weighted_divergence = (
            sum(row["divergence"] * row["block"] for row in eligible_rows)
            / sum(row["block"] for row in eligible_rows)
            if eligible_rows else 100.0
        )

        best_mapq = max(
            (row["mapq"] for row in eligible_rows),
            default=0
        )

        reasons = []

        if aligned_length < MIN_LEN:
            reasons.append("ALIGNMENT_TOO_SHORT")

        if coverage < MIN_COV:
            reasons.append("LOW_QUERY_COVERAGE")

        if weighted_divergence > MAX_DIV:
            reasons.append("HIGH_DIVERGENCE")

        if not eligible_rows:
            reasons.append("NO_ALIGNMENT_PASSES_ROW_FILTERS")

        status = "PASS" if not reasons else "REJECT_" + ",".join(reasons)

        filter_report.append([
            sample,
            contig_name,
            len(sequence),
            aligned_length,
            round(coverage, 3),
            round(weighted_divergence, 4),
            best_mapq,
            status
        ])

        if not reasons:
            accepted.append((contig_name, sequence))

    if not accepted:
        sys.exit(
            f"ERROR: Tidak ada contig yang lolos filter pada sampel {sample}."
        )

    passed[sample] = accepted
    paf_rows[sample] = rows_by_contig

# 12. INTEGRASI MULTISAMPEL PADA KOORDINAT REFERENSI
assembled = {REF_SAMPLE: reference}

assembly_report = [[
    "sample",
    "accepted_contigs",
    "reference_length_bp",
    "reference_coverage_pct",
    "N_positions",
    "conflict_positions",
    "insertion_events"
]]

assembly_report.append([
    REF_SAMPLE, 1, reference_length, 100.0, 0, 0, 0
])

for sample in query_samples:
    all_bases = [None] * reference_length
    all_qualities = [-1] * reference_length
    all_insertions = defaultdict(list)
    conflicts = set()
    covered_positions = set()
    diagnostics = defaultdict(int)

    for contig_name, sequence in passed[sample]:
        rows = paf_rows[sample].get(contig_name, [])

        (
            bases,
            insertions,
            local_conflicts,
            local_covered,
            local_diagnostics
        ) = project_contig(sequence, rows, reference_length)

        for key, value in local_diagnostics.items():
            diagnostics[key] += value

        conflicts.update(local_conflicts)
        covered_positions.update(local_covered)

        for pos, base in enumerate(bases):
            if base is None:
                continue

            if all_bases[pos] is not None and all_bases[pos] != base:
                conflicts.add(pos)
                all_bases[pos] = "N"
            elif all_bases[pos] is None:
                all_bases[pos] = base

        for boundary, values in insertions.items():
            all_insertions[boundary].extend(values)

    for pos in conflicts:
        all_bases[pos] = "N"

    if not covered_positions:
        details = ", ".join(
            f"{key}={value}"
            for key, value in sorted(diagnostics.items())
        ) or "tidak ada alignment yang dapat diproyeksikan"

        sys.exit(
            f"ERROR: Tidak ada koordinat referensi yang tercakup "
            f"pada sampel {sample}. Diagnostik: {details}"
        )

    projected = make_projected_sequence(
        all_bases,
        all_insertions
    )

    coverage_pct = (
        100.0 * len(covered_positions) / reference_length
    )

    n_count = projected.count("N")
    insertion_count = sum(
        len(values) for values in all_insertions.values()
    )

    assembled[sample] = projected

    assembly_report.append([
        sample,
        len(passed[sample]),
        reference_length,
        round(coverage_pct, 3),
        n_count,
        len(conflicts),
        insertion_count
    ])

    # Evaluasi orientasi SSC berdasarkan strand alignment.
    if ssc_parts is None:
        ssc_status = "SSC_BOUNDARY_UNCERTAIN"
        counts = ("NA", "NA", "NA", "NA")
    else:
        all_rows = [
            row
            for contig_name, _ in passed[sample]
            for row in paf_rows[sample].get(contig_name, [])
        ]

        ssc_status, counts = evaluate_ssc_orientation(
            all_rows, ssc_parts
        )

    ssc_report_rows.append([
        sample,
        ssc_info["ir_length"] if ssc_info else "NA",
        f"{ssc_info['ir_identity']:.3f}" if ssc_info else "NA",
        ";".join(f"{a}-{b}" for a, b in ssc_parts)
        if ssc_parts else "NA",
        ssc_info["ssc_length"] if ssc_info else "NA",
        ssc_status,
        *counts
    ])
# 13. PENYIMPANAN HASIL DAN LAPORAN    

if len(assembled) < 2:
    sys.exit(
        "ERROR: Kurang dari dua sekuens tersedia; MAFFT tidak dijalankan."
    )

with open("multisample_sequences.fasta", "w") as out:
    for sample in samples:
        if sample not in assembled:
            continue

        write_fasta_record(out, sample, assembled[sample])

with open("contig_filter_report.tsv", "w") as out:
    out.write(
        "sample\tcontig\tcontig_length\taligned_query_bp\t"
        "query_coverage_pct\tweighted_divergence_pct\tbest_MAPQ\tstatus\n"
    )

    for row in filter_report[1:]:
        out.write("\t".join(map(str, row)) + "\n")

with open("sample_assembly_report.tsv", "w") as out:
    out.write(
        "sample\taccepted_contigs\treference_length_bp\t"
        "reference_coverage_pct\tN_positions\t"
        "conflict_positions\tinsertion_events\n"
    )

    for row in assembly_report[1:]:
        out.write("\t".join(map(str, row)) + "\n")

with open("ssc_detection_report.tsv", "w") as out:
    out.write(
        "sample\tir_alignment_length\tir_identity_pct\t"
        "ssc_reference_intervals_0based_halfopen\tssc_length_bp\t"
        "ssc_orientation_status\tssc_forward_bp\tssc_reverse_bp\t"
        "outside_forward_bp\toutside_reverse_bp\n"
    )

    for row in ssc_report_rows:
        row = list(row)

        while len(row) < 10:
            row.append("NA")

        out.write("\t".join(map(str, row)) + "\n")

print("Proyeksi multisampel selesai.")
print("Hasil sekuens: multisample_sequences.fasta")
print("Laporan filter: contig_filter_report.tsv")
print("Laporan assembly: sample_assembly_report.tsv")
print("Laporan SSC: ssc_detection_report.tsv")
