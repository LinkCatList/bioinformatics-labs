def find_kmers(sequence: str, k: int) -> dict:
    kmers = {}
    for i in range(len(sequence) - k + 1):
        region = sequence[i:i + k]
        if region in kmers:
            kmers[region] += 1
        else:
            kmers[region] = 1

    return kmers


def find_most_frequent_kmers(kmers: dict) -> list:
    result = []
    max_cnt = max(kmers.values())
    
    for region, cnt in kmers.items():
        if cnt == max_cnt:
            result.append(region)
    
    return result


def get_kmer_frequency(kmers: dict, sequence_length: int) -> dict:
    frequency = {}

    for region, cnt in kmers.items():
        frequency[region] = cnt / (sequence_length - len(region) + 1)
    
    return frequency


def get_nucleotide_frequencies(sequence: str) -> dict:
    frequencies = {}

    for i in sequence:
        if i in frequencies:
            frequencies[i] += 1
        else:
            frequencies[i] = 1

    for nucl, cnt in frequencies.items():
        frequencies[nucl] = cnt / len(sequence)

    return frequencies


def get_expected_kmer_probability(kmer: str, nucleotide_frequencies: dict) -> float:
    probability = 1

    for i in kmer:
        probability *= nucleotide_frequencies[i]

    return probability


def expected_kmer_count(kmer: str, sequence_length: int, nucleotide_frequencies: dict) -> float:
    return (sequence_length - len(kmer) + 1) * get_expected_kmer_probability(kmer, nucleotide_frequencies)


def compare_kmer_counts(observed: int, expected: float) -> float:
    return observed / expected


sequence = "AAATGC"
frequencies = get_nucleotide_frequencies(sequence)
kmers = find_kmers(sequence, 3)

print(compare_kmer_counts(kmers["ATG"], expected_kmer_count("ATG", len(sequence), frequencies)))