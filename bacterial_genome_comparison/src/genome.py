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

