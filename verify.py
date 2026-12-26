"""Exact small-width checks of the Chang--Shrock chromatic strip determinants.

Python 3.10+, standard library only. Run "python verify.py" for the sample grid
or "python verify.py --certify" for polynomial checks at smaller widths.

The matrix side uses the original products in cond-mat/0404524, (2.7)-(2.8).
It never factors a sweep into compressed one-site maps. Only the input and
output indices are restricted, as in cond-mat/0404373, Sec. II.
"""

from argparse import ArgumentParser
from collections.abc import Iterator
from functools import cache
from math import comb, factorial, gcd, prod


def partitions(width: int, d: int) -> Iterator[tuple[int, ...]]:
    """Noncrossing partitions of d bottom roots followed by width top sites.

    Ordered around a disk, the roots have distinct labels 0,...,d-1.
    Each must connect to at least one top site. The remaining block labels
    are assigned in order of first appearance.
    """
    def extend(word: tuple[int, ...], fresh: int) -> Iterator[tuple[int, ...]]:
        if len(word) == d + width:
            top = word[d:]
            if all(root in top for root in range(d)):
                yield top
            return
        for label in range(fresh + 1):
            # Appending a repeated label would cross a block exactly when
            # the word already contains the pattern other, label, other.
            if label < fresh:
                last = len(word) - 1 - word[::-1].index(label)
                if any(word.index(other) < last for other in word[last + 1:]):
                    continue
            yield from extend(word + (label,), max(fresh, label + 1))

    yield from extend(tuple(range(d)), d)


def canonical(top: list[int], d: int) -> tuple[int, ...]:
    """Relabel unmarked blocks while leaving the bottom roots fixed."""
    ids = {r: r for r in range(d)}
    return tuple(ids.setdefault(x, len(ids)) for x in top)


class Sector:
    """Tabulate the join and detach operators on the full degree-d basis."""

    def __init__(self, width: int, d: int):
        self.width, self.d = width, d
        states = list(partitions(width, d))
        ids = {state: j for j, state in enumerate(states)}
        self.size = len(states)
        self.joins = [[] for _ in range(width - 1)]
        self.detaches = [[] for _ in range(width)]
        for j, top in enumerate(states):
            for i, (a, b) in enumerate(zip(top, top[1:])):
                if a != b and max(a, b) < d:
                    dest = None  # Merging roots lowers the degree.
                else:
                    merged = [min(a, b) if x in (a, b) else x for x in top]
                    dest = ids[canonical(merged, d)]
                self.joins[i].append(dest)

            for i, a in enumerate(top):
                if top.count(a) == 1:
                    # An unmarked singleton closes a component (weight q).
                    # Losing the last top site of a marked block kills it.
                    dest = j if a >= d else None
                else:
                    detached = list(top)
                    detached[i] = -1  # New singleton label.
                    dest = ids[canonical(detached, d)]
                self.detaches[i].append(dest)

    def transfer(self, q: int, weights: tuple[int, ...], model: str):
        """Form the reduced matrix by keeping admissible rows and columns.

        Sites are zero based here. H is a product of I-J terms. V contains
        the site updates D_i + weights[i] I. On the triangular strip,
        diagonal edges also have weight -1 and are inserted between updates.
        """
        width = self.width
        start = range(0, width - 1, 2 if model == "honeycomb" else 1)
        allowed = [j for j in range(self.size)
                   if all(self.joins[i][j] != j for i in start)]

        def edge(v, i):
            out = v.copy()
            for j, value in v.items():
                dest = self.joins[i][j]
                if dest is not None:
                    out[dest] = out.get(dest, 0) - value
            return {j: x for j, x in out.items() if x}

        def site(v, i):
            out = {j: weights[i] * x for j, x in v.items()}
            for j, value in v.items():
                dest = self.detaches[i][j]
                if dest is not None:
                    # Detaching a nonsingleton always changes its partition.
                    out[dest] = out.get(dest, 0) + (q if dest == j else 1) * value
            return {j: x for j, x in out.items() if x}

        matrix = [[0] * len(allowed) for _ in allowed]
        for col, source in enumerate(allowed):
            v = {source: 1}
            for i in start:
                v = edge(v, i)
            if model == "square":
                for i in range(width):
                    v = site(v, i)
            elif model == "honeycomb":
                # V H_even V H_odd, with the rightmost factor applied first.
                for i in range(width):
                    v = site(v, i)
                for i in range(1, width - 1, 2):
                    v = edge(v, i)
                for i in range(width):
                    v = site(v, i)
            else:
                # U_1 P_12 U_2 P_23 ... P_(L-1,L) U_L H.
                for i in reversed(range(width)):
                    v = site(v, i)
                    if i:
                        v = edge(v, i - 1)
            for row, target in enumerate(allowed):
                matrix[row][col] = v.get(target, 0)
        return matrix


def determinant(matrix: list[list[int]]) -> int:
    """Bareiss elimination with row pivoting. Consumes the input matrix."""
    size = len(matrix)
    if size == 0:
        return 1
    sign = previous = 1
    for i in range(size - 1):
        if not matrix[i][i]:
            pivot = next((j for j in range(i + 1, size) if matrix[j][i]), None)
            if pivot is None:
                return 0
            matrix[pivot], matrix[i] = matrix[i], matrix[pivot]
            sign *= -1
        row = matrix[i]
        for j in range(i + 1, size):
            target = matrix[j]
            for k in range(i + 1, size):
                numerator = row[i] * target[k] - target[i] * row[k]
                target[k], remainder = divmod(numerator, previous)
                if remainder:
                    raise ArithmeticError("Inexact division in Bareiss elimination")
            target[i] = 0
        previous = row[i]
    return sign * matrix[-1][-1]


def full(width: int, d: int) -> int:
    """Ballot number for the full degree-d basis, including width zero."""
    if width < d:
        return 0
    return comb(2 * width, width + d) - comb(2 * width, width + d + 1)


def alternating_sum(width: int, d: int, choices: int) -> int:
    return sum((-1)**j * comb(choices, j) * full(width - j, d)
               for j in range(choices + 1))


@cache
def dimension(width: int, d: int, honeycomb: bool) -> int:
    """Chromatic dimension by edge inclusion-exclusion."""
    edges = width // 2 if honeycomb else max(0, width - 1)
    return alternating_sum(width, d, edges)


def rank(matrix: list[list[int]]) -> int:
    """Integer row elimination with skipped zero columns, over the rationals."""
    r = 0
    for i in range(len(matrix)):
        pivot = next((j for j in range(r, len(matrix)) if matrix[j][i]), None)
        if pivot is None:
            continue
        matrix[pivot], matrix[r] = matrix[r], matrix[pivot]
        for j in range(r + 1, len(matrix)):
            if matrix[j][i]:
                a, b = matrix[r][i], matrix[j][i]
                row = [a * x - b * y for x, y in zip(matrix[j], matrix[r])]
                scale = gcd(*row) or 1
                matrix[j] = [x // scale for x in row]
        r += 1
    return r


def square_check(sector: Sector) -> None:
    """Check nullity and determinant order at q=1, using integer arithmetic."""
    width, d = sector.width, sector.d
    n = dimension(width, d, False)
    expected = alternating_sum(width - 1, d, width - 1)
    f = alternating_sum(width, d, width)
    samples = [sector.transfer(q, (-1,) * width, "square")
               for q in range(1, width + 2)]
    matrix = samples[0]
    observed = len(matrix) - rank([row.copy() for row in matrix])
    if len(matrix) != n or n - f != expected or observed != expected:
        raise AssertionError(f"square L={width} d={d}: {observed=} {expected=} {n=} {f=}")

    # Every entry has degree at most width. Newton interpolation at q=1
    # gives width! T'(1) via the finite difference logarithm series.
    weights = [sum((-1)**(j+1) * (factorial(width) // i) * comb(i, j)
                   for i in range(max(j, 1), width + 1))
               for j in range(width + 1)]
    derivative = [[sum(w * t[i][j] for w, t in zip(weights, samples))
                   for j in range(n)] for i in range(n)]
    # Rank n+f certifies that the derivative from kernel to cokernel
    # is an isomorphism. Thus the determinant order equals the nullity.
    block = [row + delta for row, delta in zip(matrix, derivative)]
    block.extend([0] * n + row for row in matrix)
    if rank(block) != n + f:
        raise AssertionError(f"square L={width} d={d}: first derivative test failed")


def prediction(width, d, q, model, weights):
    hc = model == "honeycomb"
    n, m, h = (dimension(width - j, d, hc) for j in range(3))
    if hc:
        return (q - 1)**((width + 1) * m) * (q - 2)**((width - 1) * h)
    if model == "triangular":
        a = 2 * m + (width - 2) * h
        b = (width - 2) * m
        return (-1)**(width * n - a - b) * (q - 2)**a * (q - 3)**b

    def factor(i, x):
        r, s = (m, 0) if i in (0, width - 1) else (h, m)
        return x**(n - r - s) * (q - 1 + x)**r * (q - 2 + x)**s

    return prod(factor(i, x) for i, x in enumerate(weights))


def check(certify: bool):
    counts = {"triangular": 0, "inhomogeneous": 0, "honeycomb": 0}
    cases = 0
    square_cases = 0
    max_width = 5 if certify else 6
    for width in range(2, max_width + 1):
        for d in range(width + 1):
            sector = Sector(width, d)
            square_check(sector)
            square_cases += 1
            for model in counts:
                hc = model == "honeycomb"
                if hc and width % 2 == 0:
                    continue
                weights = tuple(range(2, width + 2)) if model == "inhomogeneous" else (-1,) * width
                n = dimension(width, d, hc)
                # Only the detach terms introduce q. Both sides have degree
                # at most n times the number of site updates per column.
                degree = n * width * (2 if hc else 1)
                samples = range(-degree // 2, -degree // 2 + degree + 1) if certify else range(-2, 6)
                for q in samples:
                    matrix = sector.transfer(q, weights, model)
                    label = f"{model} L={width} d={d} q={q}"
                    if len(matrix) != n:
                        raise AssertionError(f"{label}: dimension {len(matrix)} != {n}")
                    actual = determinant(matrix)
                    expected = prediction(width, d, q, model, weights)
                    if actual != expected:
                        raise AssertionError(f"{label}: determinant {actual} != {expected}")
                    counts[model] += 1
                cases += 1
    for model, count in counts.items():
        print(f"{model}: {count} exact determinant comparisons")
    print(f"square: {square_cases} exact nullity and determinant-order checks at q=1")
    print(f"PASS: {sum(counts.values())} comparisons across {cases} model/width/sector cases")
    if certify:
        print("All tested cases verified identically in q for the chosen weights.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--certify", action="store_true",
                        help="use degree+1 integer points at widths 2-5 (odd honeycomb only)")
    check(parser.parse_args().certify)
