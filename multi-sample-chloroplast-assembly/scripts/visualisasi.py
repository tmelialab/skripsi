#!/usr/bin/env python3

import argparse
import csv
import sys
from pathlib import Path


def is_gap(base):
    return base in "-?."


def read_clustal(filepath):
    sequences = {}
    order = []

    allowed = set("ACGTUNRYKMSWBDHVXacgtunrykmswbdhvx-?.")

    with open(filepath, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            parts = line.split()

            if len(parts) < 2:
                continue

            name = parts[0]
            fragment = parts[1].upper()

            if name.upper() in {"CLUSTAL", "MUSCLE"}:
                continue

            if set(name) <= set("*:."):
                continue

            if not fragment or any(base not in allowed for base in fragment):
                continue

            if name not in sequences:
                sequences[name] = []
                order.append(name)

            sequences[name].append(fragment)

    aligned = {
        name: "".join(fragments)
        for name, fragments in sequences.items()
    }

    if len(aligned) < 2:
        raise ValueError("Alignment harus memiliki minimal dua sekuens.")

    lengths = {len(sequence) for sequence in aligned.values()}

    if len(lengths) != 1:
        details = ", ".join(
            f"{name}={len(sequence)}"
            for name, sequence in aligned.items()
        )
        raise ValueError(f"Panjang alignment tidak sama: {details}")

    return aligned, order


def call_variants(reference, sample, sample_name):
    rows = []
    alignment_length = len(reference)
    ref_pos = 0
    i = 0

    while i < alignment_length:
        ref_base = reference[i]
        sample_base = sample[i]

        # Insersi: referensi gap, sampel memiliki basa.
        if is_gap(ref_base) and not is_gap(sample_base):
            start_alignment = i + 1
            inserted_bases = []

            while (
                i < alignment_length
                and is_gap(reference[i])
                and not is_gap(sample[i])
            ):
                inserted_bases.append(sample[i])
                i += 1

            rows.append({
                "Sampel": sample_name,
                "Jenis variasi": "Insersi",
                "Posisi referensi (bp)": ref_pos,
                "Posisi alignment": start_alignment,
                "Basa referensi": "-",
                "Basa sampel/perubahan": "".join(inserted_bases),
                "Panjang (bp)": len(inserted_bases)
            })
            continue

        # Delesi: referensi memiliki basa, sampel gap.
        if not is_gap(ref_base) and is_gap(sample_base):
            start_alignment = i + 1
            start_reference = ref_pos + 1
            deleted_bases = []

            while (
                i < alignment_length
                and not is_gap(reference[i])
                and is_gap(sample[i])
            ):
                deleted_bases.append(reference[i])
                ref_pos += 1
                i += 1

            rows.append({
                "Sampel": sample_name,
                "Jenis variasi": "Delesi",
                "Posisi referensi (bp)": start_reference,
                "Posisi alignment": start_alignment,
                "Basa referensi": "".join(deleted_bases),
                "Basa sampel/perubahan": "-",
                "Panjang (bp)": len(deleted_bases)
            })
            continue

        if not is_gap(ref_base):
            ref_pos += 1

        # Substitusi.
        if (
            not is_gap(ref_base)
            and not is_gap(sample_base)
            and ref_base != sample_base
        ):
            rows.append({
                "Sampel": sample_name,
                "Jenis variasi": "Substitusi",
                "Posisi referensi (bp)": ref_pos,
                "Posisi alignment": i + 1,
                "Basa referensi": ref_base,
                "Basa sampel/perubahan": f"{ref_base}>{sample_base}",
                "Panjang (bp)": 1
            })

        i += 1

    return rows


def write_table(filepath, rows, fieldnames, delimiter="\t"):
    with open(filepath, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter=delimiter
        )
        writer.writeheader()
        writer.writerows(rows)


def write_marked_alignment(filepath, aligned, sequence_order, variant_positions,
                           block_size=60):
    """
    Menulis alignment CLUSTAL dengan tanda ^ pada kolom yang
    memiliki variasi pada setidaknya satu sampel dibanding referensi.
    Posisi variasi memakai koordinat alignment 1-based.
    """
    name_width = max(len(name) for name in sequence_order)
    alignment_length = len(next(iter(aligned.values())))

    with open(filepath, "w", encoding="utf-8") as out:
        out.write("CLUSTAL alignment with variation markers\n\n")

        for block_start in range(0, alignment_length, block_size):
            block_end = min(block_start + block_size, alignment_length)

            for name in sequence_order:
                fragment = aligned[name][block_start:block_end]
                out.write(
                    f"{name:<{name_width}}  {fragment}\n"
                )

            # Tanda ^ mengikuti kolom alignment yang bervariasi.
            marker = "".join(
                "^" if (position + 1) in variant_positions else " "
                for position in range(block_start, block_end)
            )
            out.write(f"{'':<{name_width}}  {marker}\n\n")


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Analisis substitusi, insersi, dan delesi "
            "dari alignment CLUSTAL hasil MAFFT."
        )
    )

    parser.add_argument(
        "--alignment",
        required=True,
        help="Path file alignment CLUSTAL"
    )
    parser.add_argument(
        "--reference",
        required=True,
        help="ID sekuens referensi yang terdapat di alignment"
    )
    parser.add_argument(
        "--outdir",
        required=True,
        help="Folder untuk menyimpan hasil analisis"
    )

    args = parser.parse_args()

    alignment_path = Path(args.alignment)
    output_dir = Path(args.outdir)
    output_dir.mkdir(parents=True, exist_ok=True)

    if not alignment_path.is_file():
        raise FileNotFoundError(
            f"File alignment tidak ditemukan: {alignment_path}"
        )

    aligned, sequence_order = read_clustal(alignment_path)

    if args.reference not in aligned:
        raise ValueError(
            f"Referensi '{args.reference}' tidak ditemukan. "
            f"ID tersedia: {', '.join(sequence_order)}"
        )

    reference = aligned[args.reference]
    alignment_length = len(reference)
    reference_length = sum(not is_gap(base) for base in reference)

    all_variants = []
    summaries = []
    variant_positions = set()

    # Bandingkan setiap sampel dengan referensi.
    for sample_name in sequence_order:
        if sample_name == args.reference:
            continue

        sample = aligned[sample_name]
        variants = call_variants(reference, sample, sample_name)
        all_variants.extend(variants)

        counts = {
            "Substitusi": 0,
            "Insersi": 0,
            "Delesi": 0
        }
        insertion_bp = 0
        deletion_bp = 0

        for variant in variants:
            kind = variant["Jenis variasi"]
            counts[kind] += 1

            if kind == "Insersi":
                insertion_bp += variant["Panjang (bp)"]
            elif kind == "Delesi":
                deletion_bp += variant["Panjang (bp)"]

            # Posisi alignment 1-based.
            start = variant["Posisi alignment"]
            length = variant["Panjang (bp)"]

            if kind == "Substitusi":
                variant_positions.add(start)
            else:
                for position in range(start, start + length):
                    variant_positions.add(position)

        summaries.append({
            "Referensi": args.reference,
            "Sampel pembanding": sample_name,
            "Panjang alignment (kolom)": alignment_length,
            "Panjang referensi (bp)": reference_length,
            "Substitusi (kejadian)": counts["Substitusi"],
            "Insersi (blok)": counts["Insersi"],
            "Insersi (total bp)": insertion_bp,
            "Delesi (blok)": counts["Delesi"],
            "Delesi (total bp)": deletion_bp,
            "Total kejadian variasi": sum(counts.values())
        })

    detail_fields = [
        "Sampel",
        "Jenis variasi",
        "Posisi referensi (bp)",
        "Posisi alignment",
        "Basa referensi",
        "Basa sampel/perubahan",
        "Panjang (bp)"
    ]

    summary_fields = [
        "Referensi",
        "Sampel pembanding",
        "Panjang alignment (kolom)",
        "Panjang referensi (bp)",
        "Substitusi (kejadian)",
        "Insersi (blok)",
        "Insersi (total bp)",
        "Delesi (blok)",
        "Delesi (total bp)",
        "Total kejadian variasi"
    ]

    write_table(
        output_dir / "detail_variasi.tsv",
        all_variants,
        detail_fields
    )
    write_table(
        output_dir / "ringkasan_variasi.tsv",
        summaries,
        summary_fields
    )
    write_table(
        output_dir / "detail_variasi.csv",
        all_variants,
        detail_fields,
        delimiter=","
    )
    write_table(
        output_dir / "ringkasan_variasi.csv",
        summaries,
        summary_fields,
        delimiter=","
    )

    write_marked_alignment(
        output_dir / "alignment.txt",
        aligned,
        sequence_order,
        variant_positions
    )

    with open(
        output_dir / "info_alignment.txt",
        "w",
        encoding="utf-8"
    ) as handle:
        handle.write(f"File alignment: {alignment_path.resolve()}\n")
        handle.write(f"Referensi: {args.reference}\n")
        handle.write(f"ID sekuens: {', '.join(sequence_order)}\n")
        handle.write(f"Panjang alignment: {alignment_length} kolom\n")
        handle.write(f"Panjang referensi tanpa gap: {reference_length} bp\n")
        handle.write("Koordinat variasi: 1-based.\n")
        handle.write(
            "alignment.txt menandai kolom yang memiliki variasi "
            "pada setidaknya satu sampel dibanding referensi.\n"
        )

    print("Analisis variasi selesai.")
    print(f"Referensi         : {args.reference}")
    print(f"Sekuens           : {', '.join(sequence_order)}")
    print(f"Panjang alignment : {alignment_length} kolom")
    print(f"Panjang referensi : {reference_length} bp")
    print(f"Folder hasil      : {output_dir.resolve()}")

    print("\nRingkasan variasi:")
    for result in summaries:
        print(
            f"{result['Sampel pembanding']}: "
            f"substitusi={result['Substitusi (kejadian)']}, "
            f"insersi={result['Insersi (blok)']} blok "
            f"({result['Insersi (total bp)']} bp), "
            f"delesi={result['Delesi (blok)']} blok "
            f"({result['Delesi (total bp)']} bp)"
        )


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)

