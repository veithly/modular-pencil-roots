# Modular pencil roots

Classify **all integer parameters** of a one-monomial polynomial family for
which there is exactly one repeated root modulo an odd prime, its multiplicity
is two, and none of its lifts is a root modulo the prime squared. Simple roots
are allowed. The result is a small collection of congruence classes, not a
search through a user-chosen range.

Python 3.10 or later, no dependencies. Copy `pencil.py` into your project.

```python
from pencil import classify, select

# X² - 2X + s, modulo 5
family = classify([0, -2, 1], exponent=0, prime=5)[1]
assert family.root == 1
assert family.first_at_least(1) == 6
assert family.accepts(6) and not family.accepts(26)
assert list(select([0, -2, 1], 0, 5, [1, -4, 26, 31])) == [(-4, 1), (31, 1)]
```

Coefficients run from lowest degree to highest. The parameter is **added** to
the coefficient at the specified nonnegative exponent; it does not replace it.
Missing terms are zero. Each output key is a parameter residue modulo the
prime. A family allows every parameter in its class except, when `excluded`
is not `None`, that single parameter residue modulo the prime squared.
The example has class 1 modulo 5 with 1 modulo 25 excluded.

## Method

Write the polynomial as A + sB, where B is a monomial. At each possible root,
solve A + sB = A′ + sB′ = 0 modulo p as two linear equations in s. At nonzero
roots B is invertible; the zero root is handled separately. Count **all**
common roots before testing the second derivative or lifts. An extra repeated
root invalidates uniqueness even if that root lifts.

At a repeated root r, expanding the polynomial at r + jp gives the same value
as at r modulo p², for every j. Thus a single evaluation tests every lift.
When B is a unit, exactly one class of s modulo p² is excluded by this test.

For d input coefficients, the algorithm uses O(pd) Horner steps, O(p) modular
inverses and powers, and O(d + p) storage. Prime validation uses trial division.
Choose small or medium primes; the algorithm enumerates every field element.
No floating point is used.

## Test

```sh
python -m unittest -v
```

The independent reference evaluates ordinary powers, both derivatives, and
all candidate root lifts directly. Cases include all 81 ternary cubics at
five varying exponents and two primes, plus 220 seeded mixed-degree inputs.
