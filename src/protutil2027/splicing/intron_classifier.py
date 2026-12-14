"""Intron-level pairwise alternative splicing classifiers."""

from __future__ import annotations

from ..models.transcript import Transcript

Intron = tuple[int, int]


def get_internal_introns(t_i: Transcript, t_j: Transcript) -> tuple[list[Intron], list[Intron]]:
    """
    Extract introns within the shared internal bounding region between two transcripts.
    """
    largest_cds = (min(t_i.cds_loc[0], t_j.cds_loc[0]), max(t_i.cds_loc[-1], t_j.cds_loc[-1]))
    smallest_rna = (max(t_i.chrom_loc[0], t_j.chrom_loc[0]), min(t_i.chrom_loc[-1], t_j.chrom_loc[-1]))

    def _filter(introns: tuple[Intron, ...]) -> list[Intron]:
        return [
            intr
            for intr in introns
            if (
                intr[1] >= largest_cds[0]
                and intr[0] <= largest_cds[1]
                and intr[0] >= smallest_rna[0]
                and intr[1] <= smallest_rna[1]
            )
        ]

    return _filter(t_i.introns), _filter(t_j.introns)


def _remove_matched(source: list[Intron], to_remove: list[Intron]) -> list[Intron]:
    remove_set = set(to_remove)
    return [intr for intr in source if intr not in remove_set]


def classify_mutually_exclusive(
    introns_i: list[Intron],
    introns_j: list[Intron],
) -> tuple[bool, list[Intron], list[Intron], list[tuple[int, int, int]]]:
    """Detect mutually exclusive exon pairs flanked by shared 5' and 3' splice sites."""
    matched_i: list[Intron] = []
    matched_j: list[Intron] = []
    events: list[tuple[int, int, int]] = []

    for i in range(len(introns_i) - 1):
        for j in range(len(introns_j) - 1):
            if introns_i[i][0] == introns_j[j][0] and introns_i[i + 1][1] == introns_j[j + 1][1]:
                d, e = introns_i[i][1], introns_i[i + 1][0]
                b, c = introns_j[j][1], introns_j[j + 1][0]
                if (b < d and c < e) or (b > d and c > e):
                    events.append((introns_i[i][0], d, b))
                    matched_i.extend((introns_i[i], introns_i[i + 1]))
                    matched_j.extend((introns_j[j], introns_j[j + 1]))

    return (
        bool(events),
        _remove_matched(introns_i, matched_i),
        _remove_matched(introns_j, matched_j),
        events,
    )


def classify_cassette_exon(
    introns_i: list[Intron],
    introns_j: list[Intron],
) -> tuple[bool, list[Intron], list[Intron], list[tuple[int, int, int]]]:
    """Detect cassette (skipped) exons where one intron spans two consecutive partner introns."""
    matched_i: list[Intron] = []
    matched_j: list[Intron] = []
    events: list[tuple[int, int, int]] = []

    for i in range(len(introns_i)):
        for j in range(len(introns_j) - 1):
            if introns_i[i][0] == introns_j[j][0] and introns_i[i][1] == introns_j[j + 1][1]:
                events.append((introns_i[i][0], introns_i[i][1], introns_j[j][1]))
                matched_i.append(introns_i[i])
                matched_j.extend((introns_j[j], introns_j[j + 1]))

    for j in range(len(introns_j)):
        for i in range(len(introns_i) - 1):
            if introns_j[j][0] == introns_i[i][0] and introns_j[j][1] == introns_i[i + 1][1]:
                events.append((introns_j[j][0], introns_i[i][1], introns_j[j][1]))
                matched_j.append(introns_j[j])
                matched_i.extend((introns_i[i], introns_i[i + 1]))

    return (
        bool(events),
        _remove_matched(introns_i, matched_i),
        _remove_matched(introns_j, matched_j),
        events,
    )


def classify_alt_five(
    introns_i: list[Intron],
    introns_j: list[Intron],
) -> tuple[bool, list[Intron], list[Intron], list[tuple[int, int, int]]]:
    """Detect alternative 5' splice sites (shared 3'SS, differing 5'SS)."""
    matched_i: list[Intron] = []
    matched_j: list[Intron] = []
    events: list[tuple[int, int, int]] = []

    for intr_i in introns_i:
        for intr_j in introns_j:
            if intr_i[1] == intr_j[1] and intr_i[0] != intr_j[0]:
                events.append((intr_i[0], intr_j[0], intr_i[1]))
                matched_i.append(intr_i)
                matched_j.append(intr_j)

    return (
        bool(events),
        _remove_matched(introns_i, matched_i),
        _remove_matched(introns_j, matched_j),
        events,
    )


def classify_alt_three(
    introns_i: list[Intron],
    introns_j: list[Intron],
) -> tuple[bool, list[Intron], list[Intron], list[tuple[int, int, int]]]:
    """Detect alternative 3' splice sites (shared 5'SS, differing 3'SS)."""
    matched_i: list[Intron] = []
    matched_j: list[Intron] = []
    events: list[tuple[int, int, int]] = []

    for intr_i in introns_i:
        for intr_j in introns_j:
            if intr_i[0] == intr_j[0] and intr_i[1] != intr_j[1]:
                events.append((intr_i[0], intr_i[1], intr_j[1]))
                matched_i.append(intr_i)
                matched_j.append(intr_j)

    return (
        bool(events),
        _remove_matched(introns_i, matched_i),
        _remove_matched(introns_j, matched_j),
        events,
    )


def classify_intron_retention(
    introns_i: list[Intron],
    introns_j: list[Intron],
    di: float,
    dj: float,
) -> tuple[bool, list[Intron], list[Intron], list[tuple[Intron | None, Intron | None]]]:
    """Detect retained introns among remaining unshared introns where expression shifts down (di < 0)."""
    only_i = list(set(introns_i) - set(introns_j))
    only_j = list(set(introns_j) - set(introns_i))
    events: list[tuple[Intron | None, Intron | None]] = []
    if only_i and di < 0:
        events.extend((o, None) for o in only_i)
    if only_j and dj < 0:
        events.extend((None, o) for o in only_j)
    return bool(events), introns_i, introns_j, events


def classify_intron_removal(
    introns_i: list[Intron],
    introns_j: list[Intron],
    di: float,
    dj: float,
) -> tuple[bool, list[Intron], list[Intron], list[tuple[Intron | None, Intron | None]]]:
    """Detect removed introns among remaining unshared introns where expression shifts up (di > 0)."""
    only_i = list(set(introns_i) - set(introns_j))
    only_j = list(set(introns_j) - set(introns_i))
    events: list[tuple[Intron | None, Intron | None]] = []
    if only_i and di > 0:
        events.extend((o, None) for o in only_i)
    if only_j and dj > 0:
        events.extend((None, o) for o in only_j)
    return bool(events), introns_i, introns_j, events
