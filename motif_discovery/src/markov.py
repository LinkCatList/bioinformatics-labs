alphabet = "ATGC"

def count_transitions(sequence: str) -> dict:
    transitions = {}

    for i in range(len(sequence) - 1):
        transition = sequence[i:i + 2]
        if transition in transitions:
            transitions[transition] += 1
        else:
            transitions[transition] = 1

    return transitions


def get_transition_probabilities(transitions: dict) -> dict:
    probabilities = {}

    for first in alphabet:
        all_transitions_cnt = 0
        probabilities[first] = {}

        for second in alphabet:
            transition = first + second
            if transition in transitions:
                all_transitions_cnt += transitions[transition]

        for second in alphabet:
            transition = first + second
            if transition in transitions:
                probabilities[first][second] = transitions[transition] / all_transitions_cnt

    return probabilities


print(get_transition_probabilities(count_transitions("AATATGAT")))