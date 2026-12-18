from Bio import SeqIO
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

class Genome:
    def __init__(self, source: str, is_file: bool = False):
        if is_file:
            record = SeqIO.read(source, "fasta")
            self.sequence = str(record.seq).upper()
            self.name = record.description
        else:
            self.sequence = source.upper()
            self.name = "Unknown"

        self.fill()
    
    def fill(self):
        self.length = len(self.sequence)

        self.counts = {
            "A": self.sequence.count("A"),
            "T": self.sequence.count("T"),
            "G": self.sequence.count("G"),
            "C": self.sequence.count("C"),
        }

        self.unknown_count = 0
        for key in self.sequence:
            if key not in self.counts:
                self.unknown_count += 1
    
    def gc_content(self) -> float:
        known_count = len(self.sequence) - self.unknown_count
        if known_count == 0:
            return None
        gc_count = self.counts["G"] + self.counts["C"]
        return gc_count / known_count * 100

    def at_content(self) -> float:
        known_count = len(self.sequence) - self.unknown_count
        if known_count == 0:
            return None
        at_count = self.counts["A"] + self.counts["T"]
        return at_count / known_count * 100

    def gc_skew(self) -> float:
        gc_count = self.counts["G"] + self.counts["C"]
        if gc_count == 0:
            return 0
        return (self.counts["G"] - self.counts["C"]) / (self.counts["G"] + self.counts["C"])

    def at_skew(self) -> float:
        at_count = self.counts["A"] + self.counts["T"]
        if at_count == 0:
            return 0
        return (self.counts["A"] - self.counts["T"]) / (self.counts["A"] + self.counts["T"])


def general_analyze_genome(sequence_path: str) -> dict:
    genome = Genome(sequence_path, is_file=True)

    return {
        "genome": genome.name,
        "length": genome.length,
        "counts": genome.counts,
        "unknown_count": genome.unknown_count,
        "gc_content": genome.gc_content(),
        "at_content": genome.at_content(),
        "gc_skew": genome.gc_skew(),
        "at_skew": genome.at_skew(),
    }

def partial_analyze_genome(sequence: str, partial_length: int) -> dict:
    if partial_length <= 0:
        raise ValueError(f"invalid partial_length: {partial_length}")

    result = []
    for i in range(0, len(sequence), partial_length):
        partial_sequence = sequence[i:i+partial_length]
        partial_genome = Genome(partial_sequence)
        
        result.append({
            "start": i,
            "end": i + len(partial_sequence),
            "length": partial_genome.length,
            "counts": partial_genome.counts,
            "unknown_count": partial_genome.unknown_count,
            "gc_content": partial_genome.gc_content(),
            "at_content": partial_genome.at_content(),
            "gc_skew": partial_genome.gc_skew(),
            "at_skew": partial_genome.at_skew(),
        })

    return result
