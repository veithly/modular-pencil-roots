"""Classify unique, non-liftable double roots in an integer polynomial pencil.

Coefficients are in ascending degree order. Python 3.10+, standard library only.
"""

from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from math import isqrt
from operator import index


@dataclass(frozen=True)
class Family:
    """One residue class of parameters with at most one excluded lift."""

    prime: int
    residue: int
    root: int
    excluded: int | None

    def accepts(self, parameter: int) -> bool:
        """Is this integer parameter in the family? Negative values are fine."""
        s = index(parameter)
        p = self.prime
        return s % p == self.residue and s % (p * p) != self.excluded

    def first_at_least(self, lower: int) -> int:
        """Smallest member greater than or equal to the supplied integer."""
        lo = index(lower)
        s = lo + (self.residue - lo) % self.prime
        return s if self.accepts(s) else s + self.prime


def _jet(a: tuple[int, ...], r: int, p: int) -> tuple[int, int, int]:
    """Horner evaluation of f mod p², f' mod p and f'' mod p."""
    f = g = h = 0
    for c in reversed(a):
        h = (h * r + 2 * g) % p
        g = (g * r + f) % p
        f = (f * r + c) % (p * p)
    return f, g, h


def classify(coefficients: Iterable[int], exponent: int, prime: int) -> dict[int, Family]:
    """Classify P_s(X) = sum(a_i X^i) + s X^exponent for an odd prime.

    Return a dict keyed by s mod prime. A member has exactly one common
    residue root of P_s and its derivative, the second derivative there is
    nonzero, and no lift of the root solves P_s mod prime². All other
    residue roots, if any, must be simple. The input may include a base
    coefficient of the varying monomial. An empty iterable means zero.
    """
    p, e = index(prime), index(exponent)
    if p < 3 or p % 2 == 0 or any(p % j == 0 for j in range(3, isqrt(p) + 1, 2)):
        raise ValueError("prime must be an odd prime")
    if e < 0:
        raise ValueError("exponent must be nonnegative")
    p2 = p * p
    a = tuple(index(c) % p2 for c in coefficients)
    seen: set[int] = set()
    result: dict[int, Family] = {}
    for r in range(p):
        f, g, h = _jet(a, r, p)
        b = pow(r, e, p2)
        db = e * pow(r, e - 1, p) % p if e else 0
        ddb = e * (e - 1) * pow(r, e - 2, p) % p if e >= 2 else 0
        if b % p:
            choices = (-f * pow(b, -1, p) % p,)
        elif f % p:
            continue
        elif db:
            choices = (-g * pow(db, -1, p) % p,)
        elif g % p:
            continue
        else:
            # Only possible at r = 0, and only once in the whole run.
            choices = range(p)
        for s in choices:
            if (g + s * db) % p:
                continue
            # Count repeated roots *before* applying either quality test.
            # Even a liftable or higher-order second root spoils uniqueness.
            if s in seen:
                result.pop(s, None)
                continue
            seen.add(s)
            if (h + s * ddb) % p == 0:
                continue
            if b % p:
                excluded = -f * pow(b, -1, p2) % p2
            elif (f + s * b) % p2 == 0:
                continue
            else:
                excluded = None
            result[s] = Family(p, s, r, excluded)
    return dict(sorted(result.items()))


def select(coefficients: Iterable[int], exponent: int, prime: int,
           parameters: Iterable[int]) -> Iterator[tuple[int, int]]:
    """Yield (parameter, root) pairs, preserving order and duplicates."""
    groups = classify(coefficients, exponent, prime)
    for parameter in parameters:
        s = index(parameter)
        family = groups.get(s % index(prime))
        if family is not None and family.accepts(s):
            yield s, family.root
