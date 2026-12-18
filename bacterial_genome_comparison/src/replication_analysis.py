from Bio import SeqIO
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

from genome import Genome
from analysis import general_analyze_genome, partial_analyze_genome, cumulative_gc_skew, analyze_replication

from scipy.signal import find_peaks

ecoli = Genome("data/raw/ecoli.fasta", is_file=True)
salmonella = Genome("data/raw/salmonella.fasta", is_file=True)
bsubtilis = Genome("data/raw/bsubtilis.fasta", is_file=True)

analyze_replication(ecoli, 3_923_882, 1_339_769, 1_682_272, "ecoli")
analyze_replication(salmonella, 4_083_976, 1_629_676, 1_629_703, "salmonella")
analyze_replication(bsubtilis, 1_881, 1_776_000, 2_193_000, "bsubtilis")