from Bio import SeqIO
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

from genome import Genome
from analysis import general_analyze_genome, partial_analyze_genome, cumulative_gc_skew

genome = Genome("data/raw/ecoli.fasta", is_file=True)

partial_results = partial_analyze_genome(
    genome.sequence,
    100_000
)

partial_df = pd.DataFrame(partial_results)
partial_df.to_csv("results/ecoli_windows.csv", index=False)

fig, axes = plt.subplots(3, 1, figsize=(12, 8))
fig.subplots_adjust(hspace=0.6)

axes[0].plot(
    partial_df["start"] / 1_000_000,
    partial_df["gc_content"]
)

axes[0].set_xlabel("Genome position (Mbp)")
axes[0].set_ylabel("GC content (%)")
axes[0].set_title("GC content along E. coli chromosome")


axes[1].plot(
    partial_df["start"] / 1_000_000,
    partial_df["gc_skew"]
)

axes[1].set_xlabel("Genome position (Mbp)")
axes[1].set_ylabel("GC skew (%)")
axes[1].set_title("GC skew along E. coli chromosome")


cumulative_gc_skew_results = cumulative_gc_skew(genome.sequence)

axes[2].plot(
    cumulative_gc_skew_results
)

axes[2].set_xlabel("Genome position (bp)")
axes[2].set_ylabel("Сumulative GC skew")
axes[2].set_title("Сumulative GC skew for E. coli chromosome")

fig.savefig("results/ecoli_gc_profile.png", dpi=300)
