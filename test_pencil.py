import itertools
import random
import unittest

from pencil import classify, select


def brute(a, e, p):
    """Direct derivatives and explicit root lifts; no Horner or elimination."""
    values = {}
    for s in range(p*p):
        b = list(a) + [0] * max(0, e + 1 - len(a))
        b[e] += s

        def f(r):
            return sum(c * r**i for i, c in enumerate(b))

        def g(r):
            return sum(i*c*r**(i-1) for i, c in enumerate(b) if i)

        roots = [r for r in range(p) if f(r) % p == g(r) % p == 0]
        if len(roots) == 1:
            r, = roots
            h = sum(i*(i-1)*c*r**(i-2) for i, c in enumerate(b) if i >= 2)
            if h % p and all(f(r + j*p) % (p*p) for j in range(p)):
                values[s] = r
    return values


class Tests(unittest.TestCase):
    def check(self, a, e, p):
        truth = brute(a, e, p)
        self.assertEqual(dict(select(iter(a), e, p, range(p*p))), truth)
        for family in classify(a, e, p).values():
            for lower in (-37, 0, 125):
                got = family.first_at_least(lower)
                self.assertTrue(lower <= got < lower + 2*p)
                self.assertTrue(family.accepts(got))
                self.assertFalse(any(family.accepts(i) for i in range(lower, got)))

    def test_exhaustive_small_cubics(self):
        for a in itertools.product((-1, 0, 1), repeat=4):
            for e in range(5):
                for p in (3, 5):
                    self.check(a, e, p)

    def test_seeded_mixed_degrees(self):
        rng = random.Random(72014)
        for _ in range(220):
            a = [rng.randint(-500, 500) for _ in range(rng.randrange(13))]
            self.check(a, rng.randrange(13), rng.choice((3, 5, 7, 11)))

    def test_zero_shared_root(self):
        self.assertEqual(list(select([5, 0, 1], 2, 5, [-1, 0, 1, 4, 1])),
                         [(0, 0), (1, 0), (1, 0)])
        self.assertEqual(classify([0, 0, 1], 3, 5), {})

    def test_excluded_lift(self):
        # X² - 2X + s has its double root at 1 for s = 1 mod 5.
        f = classify([0, -2, 1], 0, 5)[1]
        self.assertEqual((f.residue, f.root, f.excluded), (1, 1, 1))
        self.assertEqual(f.first_at_least(1), 6)
        self.assertEqual(list(select([0, -2, 1], 0, 5, [1, -4, 26, 31])),
                         [(-4, 1), (31, 1)])

    def test_multiple_repeated_roots_invalidate(self):
        # X² ((X-1)² + 5) has a liftable double root at 0 and a
        # nonliftable one at 1. Neither qualifies for parameter zero.
        self.assertNotIn(0, classify([0, 0, 6, -2, 1], 3, 5))

    def test_empty_and_vanishing_derivative(self):
        self.check([], 0, 3)
        self.check([5, 0, 1], 5, 5)
        self.check([7, 10, 3], 1, 7)
        self.assertEqual(classify([], 10**6, 7), {})

    def test_invalid(self):
        for p in (-1, 0, 1, 2, 4, 9, 15, 25, 49):
            with self.assertRaises(ValueError):
                classify([], 0, p)
        with self.assertRaises(ValueError):
            classify([], -1, 3)
        with self.assertRaises(TypeError):
            classify([1.5], 0, 3)


if __name__ == "__main__":
    unittest.main()
