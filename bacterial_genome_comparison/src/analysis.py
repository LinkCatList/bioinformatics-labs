from genome import Genome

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

def partial_analyze_genome(sequence: str, partial_length: int) -> list[dict]:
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


def cumulative_gc_skew(sequence: str) -> list:
    result = []
    cnt = 0
    for i in sequence:
        if i == "G":
            cnt += 1
        elif i == "C":
            cnt -= 1
        result.append(cnt)
    return result