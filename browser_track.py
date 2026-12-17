import csv
import gzip
import json
from pathlib import Path

project = Path(__file__).resolve().parent
results = project / "results"
annotation = json.loads((project / "FAT2_ensembl.json").read_text(encoding="utf-8"))
metadata = json.loads((project / "ENCFF618NVV.json").read_text(encoding="utf-8"))
assert annotation["assembly_name"] == "GRCh38"
assert metadata["assembly"] == "GRCh38"
tx = next(t for t in annotation["Transcript"] if t["id"] == "ENST00000261800")
chrom = "chr" + tx["seq_region_name"]
strand = "-" if tx["strand"] == -1 else "+"
tss = tx["end"] if strand == "-" else tx["start"]
# Convert an inclusive, transcription-oriented [-750, +250] window to BED.
lo = tss - (250 if strand == "-" else 750) - 1
hi = tss + (750 if strand == "-" else 250)
with gzip.open(project / "ENCFF618NVV.bed.gz", "rt") as file:
    peaks = [line.rstrip().split("\t") for line in file if line.startswith("chr")]
chrom_peaks = [p for p in peaks if p[0] == chrom]
assert chrom_peaks, "The expected chromosome is absent from the peak file"

def overlapping(peaks, start, end):
    return [p for p in peaks if int(p[1]) < end and int(p[2]) > start]

hits = overlapping(chrom_peaks, lo, hi)
nearby = overlapping(chrom_peaks, lo - 10000, hi + 10000)
track = [
    f"browser position {chrom}:{lo - 1000}-{hi + 1000}",
    'track name="FAT2_promoter" description="FAT2 MANE Select promoter (hg38)" visibility=pack color=28,112,146',
    f"{chrom}\t{lo}\t{hi}\tFAT2_promoter\t0\t{strand}",
]
if nearby:
    track.append('track name="ARID3A_MCF7" description="ENCFF618NVV ARID3A MCF-7 peaks" visibility=pack color=171,64,52')
    for index, peak in enumerate(sorted(nearby, key=lambda p: int(p[1])), 1):
        track.append("\t".join([*peak[:3], f"ARID3A_peak_{index}"]))
(results / "FAT2_ARID3A_hg38.bed").write_text("\n".join(track) + "\n", encoding="ascii")
row = {
    "target": "FAT2", "factor": "ARID3A", "assembly": "hg38", "transcript": f'{tx["id"]}.{tx["version"]}',
    "strand": strand, "tss_1_based": tss, "chrom": chrom, "start_0_based": lo,
    "end_exclusive": hi, "assay": "ENCSR231ENE", "cell_line": "MCF-7",
    "peak_file": "ENCFF618NVV", "peak_output_type": metadata["output_type"],
    "genomewide_peaks": len(peaks), "promoter_peak_count": len(hits),
    "status": "overlapping peak" if hits else "assay available, no called promoter peak",
    "overlaps": ";".join(":".join(p[:3]) for p in hits),
    "within_10kb": ";".join(":".join(p[:3]) for p in nearby),
}
with (results / "FAT2_binding_evidence.csv").open("w", encoding="utf-8", newline="") as file:
    writer = csv.DictWriter(file, fieldnames=row.keys())
    writer.writeheader()
    writer.writerow(row)
print(json.dumps(row, indent=2))
