from Bio import SeqIO
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

from genome import Genome, general_analyze_genome, partial_analyze_genome


genomes = [
    "data/raw/ecoli.fasta",
    "data/raw/bsubtilis.fasta",
    "data/raw/salmonella.fasta",
]

general_results = [general_analyze_genome(path) for path in genomes]

df = pd.DataFrame(general_results)

df.to_csv("results/genome_comparison.csv", index=False)


labels = ["E. coli", "B. subtilis", "S. enterica"]

plt.figure(figsize=(8, 5))
plt.bar(labels, df["length"] / 1_000_000)
plt.ylabel("Genome size (Mbp)")
plt.title("Comparison of bacterial genome sizes")
plt.savefig("results/genome_sizes.png", dpi=300)

plt.figure(figsize=(8, 5))
plt.bar(labels, df["gc_content"])
plt.ylabel("GC content (%)")
plt.title("GC content of bacterial genomes")
plt.ylim(0, 60)
plt.savefig("results/gc_content.png", dpi=300)



genome = Genome("data/raw/ecoli.fasta", is_file=True)

partial_results = partial_analyze_genome(
    genome.sequence,
    10_000
)

partial_df = pd.DataFrame(partial_results)
partial_df.to_csv("results/ecoli_windows.csv", index=False)

plt.figure(figsize=(12, 5))

plt.plot(
    partial_df["start"] / 1_000_000,
    partial_df["gc_content"]
)

plt.xlabel("Genome position (Mbp)")
plt.ylabel("GC content (%)")
plt.title("GC content along E. coli chromosome")

plt.savefig("results/ecoli_gc_profile.png", dpi=300)
plt.show()

high_gc = partial_df[partial_df["gc_content"] > 60]
low_gc = partial_df[partial_df["gc_content"] < 40]

print("High GC regions:")
print(high_gc[["start", "end", "gc_content"]])

print("Low GC regions:")
print(low_gc[["start", "end", "gc_content"]])