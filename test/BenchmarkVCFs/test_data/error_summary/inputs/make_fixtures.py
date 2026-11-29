"""Generate the tiny synthetic fixtures for the BenchmarkVCFs error_summary test.

Truth has 6 SNPs and 4 INDELs on a 2 kb random contig. The query calls 3 of the SNPs and
2 of the INDELs correctly, and adds 2 false-positive SNPs and 1 false-positive INDEL, so the
expected whole-genome counts are SNP FP=2, FN=3 and INDEL FP=1, FN=2.

The VCFs are not committed (*.vcf / *.vcf.gz are gitignored); regenerate them and upload with:

    python3 make_fixtures.py
    bgzip test.truth.vcf && tabix -p vcf test.truth.vcf.gz
    bgzip test.query.vcf && tabix -p vcf test.query.vcf.gz
    samtools faidx test.fasta
    gsutil cp test.* gs://broad-gp-hydrogen-palantir-workflows-test-data/BenchmarkVCFs/error_summary/inputs/
    gsutil cp ../outputs/ErrorSummary.tsv gs://broad-gp-hydrogen-palantir-workflows-test-data/BenchmarkVCFs/error_summary/outputs/
"""
import random

random.seed(20261129)
CONTIG = "chr1"
LENGTH = 2000
SEQ = "".join(random.choice("ACGT") for _ in range(LENGTH))


def alt_base(ref):
    return {"A": "C", "C": "G", "G": "T", "T": "A"}[ref]


def snp(pos, gt):
    ref = SEQ[pos - 1]
    return (pos, ref, alt_base(ref), gt)


def deletion(pos, length, gt):
    return (pos, SEQ[pos - 1:pos + length], SEQ[pos - 1], gt)


def insertion(pos, inserted, gt):
    return (pos, SEQ[pos - 1], SEQ[pos - 1] + inserted, gt)


TP = [snp(101, "0/1"), snp(201, "1/1"), snp(301, "0/1"),
      deletion(1001, 2, "0/1"), insertion(1101, "TTG", "1/1")]
FN = [snp(401, "0/1"), snp(501, "0/1"), snp(601, "1/1"),
      deletion(1201, 3, "0/1"), insertion(1301, "CA", "0/1")]
FP = [snp(701, "0/1"), snp(801, "0/1"), insertion(1501, "GGT", "0/1")]


def write_vcf(path, sample, records):
    with open(path, "w") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write(f"##contig=<ID={CONTIG},length={LENGTH}>\n")
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        out.write('##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">\n')
        out.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n")
        for pos, ref, alt, gt in sorted(records):
            out.write(f"{CONTIG}\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT:GQ\t{gt}:50\n")


with open("test.fasta", "w") as fasta:
    fasta.write(f">{CONTIG}\n")
    for i in range(0, LENGTH, 60):
        fasta.write(SEQ[i:i + 60] + "\n")

write_vcf("test.truth.vcf", "TRUTH", TP + FN)
write_vcf("test.query.vcf", "QUERY", TP + FP)

# Stratifier covering the SNP FN at 601, both SNP FPs, and the two TP INDELs
with open("test.stratifier.bed", "w") as bed:
    bed.write(f"{CONTIG}\t550\t1150\n")
