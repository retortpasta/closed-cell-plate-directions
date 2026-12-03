#!/usr/bin/env python3
"""Exact fourth moments of closed-cell membranes with integer wall normals."""

import argparse
from fractions import Fraction
from itertools import product
from math import gcd, prod


def cubic_diagonal_design():
    """The exact seven-family constant-volume-weight design."""
    axes = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    diagonals = [(1, s, t) for s, t in product((-1, 1), repeat=2)]
    return [(n, Fraction(2, 15)) for n in axes] + [
        (n, Fraction(3, 20)) for n in diagonals
    ]


def six_family_design(p, q):
    """Six equal-weight primitive normals, all with norm squared p²+q²."""
    if p < 1 or q < 1 or gcd(p, q) != 1:
        raise ValueError("p and q must be positive coprime integers")
    normals = [
        (0, q, p), (0, q, -p),
        (q, p, 0), (q, -p, 0),
        (p, 0, q), (-p, 0, q),
    ]
    return [(n, Fraction(1, 6)) for n in normals]


def moment(design, indices):
    """One rank-four component M_ijkl, evaluated without square roots."""
    if len(indices) != 4 or any(i not in (0, 1, 2) for i in indices):
        raise ValueError("use four indices, each in {0, 1, 2}")
    return sum(
        weight * Fraction(
            prod(normal[i] for i in indices),
            sum(x * x for x in normal) ** 2,
        )
        for normal, weight in design
    )


def six_operator_error(p, q):
    """Absolute operator-norm error on symmetric matrices (Frobenius metric)."""
    delta = moment(six_family_design(p, q), (0, 0, 1, 1)) - Fraction(1, 15)
    return 3 * abs(delta)


def optimal_cyclic_pair(index_limit):
    """Return the optimal coprime (p, q) with 1 <= q <= p <= index_limit."""
    if index_limit < 1:
        raise ValueError("index_limit must be a positive integer")
    p, q = 1, 1
    while p + q <= index_limit:
        p, q = p + q, p
    return p, q


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("p", nargs="?", type=int, default=None)
    parser.add_argument("q", nargs="?", type=int, default=None)
    parser.add_argument("--max-index", type=int, metavar="L",
                        help="choose the best cyclic pair under index limit L")
    args = parser.parse_args()
    if args.max_index is not None and (args.p is not None or args.q is not None):
        parser.error("choose explicit indices or --max-index")
    try:
        if args.max_index is None:
            p = args.p if args.p is not None else 13
            q = args.q if args.q is not None else 8
        else:
            p, q = optimal_cyclic_pair(args.max_index)
        six = six_family_design(p, q)
    except ValueError as error:
        parser.error(str(error))
    for label, design in (("seven families", cubic_diagonal_design()),
                          (f"six families ({p}, {q})", six)):
        print(label)
        print("  M1111 =", moment(design, (0, 0, 0, 0)))
        print("  M1122 =", moment(design, (0, 0, 1, 1)))
    print("six-family moment-operator error =", six_operator_error(p, q))


if __name__ == "__main__":
    main()
