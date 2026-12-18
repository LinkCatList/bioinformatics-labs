from Bio import SeqIO
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

from genome import Genome
from analysis import general_analyze_genome, partial_analyze_genome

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