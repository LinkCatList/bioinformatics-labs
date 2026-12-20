from genome import Genome
import pandas as pd
import matplotlib.pyplot as plt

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

def analyze_replication(genome: Genome, oric: int, terminus_start: int, terminus_end: int, name: str) -> None:
    cumulative_gc_skew_results = cumulative_gc_skew(genome.sequence)
    partial_results = partial_analyze_genome(
        genome.sequence,
        100_000
    )

    min_index = cumulative_gc_skew_results.index(min(cumulative_gc_skew_results))
    max_index = cumulative_gc_skew_results.index(max(cumulative_gc_skew_results))

    if oric < terminus_start:
        arm_1 = genome.sequence[oric:terminus_start]
        arm_2 = genome.sequence[terminus_end:] + genome.sequence[:oric]
    else:
        arm_1 = genome.sequence[oric:] + genome.sequence[:terminus_start]
        arm_2 = genome.sequence[terminus_end:oric]

    arm_1_genome = Genome(arm_1)
    arm_2_genome = Genome(arm_2)

    print(arm_1_genome.length)
    print(arm_2_genome.length)

    print(arm_1_genome.gc_skew())
    print(arm_2_genome.gc_skew())

    partial_df = pd.DataFrame(partial_results)
    partial_df.to_csv(f"results/{name}_windows.csv", index=False)

    fig, axes = plt.subplots(3, 1, figsize=(12, 8))
    fig.subplots_adjust(hspace=0.6)

    axes[0].plot(
        partial_df["start"] / 1_000_000,
        partial_df["gc_content"]
    )

    axes[0].set_xlabel("Genome position (Mbp)")
    axes[0].set_ylabel("GC content (%)")
    axes[0].set_title(f"GC content along {name} chromosome")


    axes[1].plot(
        partial_df["start"] / 1_000_000,
        partial_df["gc_skew"]
    )

    axes[1].set_xlabel("Genome position (Mbp)")
    axes[1].set_ylabel("GC skew")
    axes[1].set_title(f"GC skew along {name} chromosome")

    axes[2].plot(
        cumulative_gc_skew_results
    )

    axes[2].scatter(
        [min_index, max_index],
        [
            cumulative_gc_skew_results[min_index],
            cumulative_gc_skew_results[max_index]
        ],
        color="black",
        label="Global extrema",
        zorder=5
    )

    axes[2].axvline(
        x=oric,
        color="red",
        linestyle="--",
        label="origin of replication"
    )

    axes[2].axvspan(
        terminus_start,
        terminus_end,  
        alpha=0.2,
        color="green",
        label="terminus region"
    )

    axes[2].legend(loc="upper left")

    axes[2].set_xlabel("Genome position (bp)")
    axes[2].set_ylabel("Сumulative GC skew")
    axes[2].set_title(f"Сumulative GC skew for {name} chromosome")

    fig.savefig(f"results/{name}_profile.png", dpi=300)
    plt.close(fig)

