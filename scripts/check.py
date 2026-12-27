"""Exact finite checks for PC-10662 with SymPy and optional python-flint."""

from itertools import product
from collections import defaultdict
from sympy import Matrix, Poly, Rational, eye, ones, zeros, symbols

lam = symbols("x")


def hub(quarter_degree, m):
    """Build each bond from two ends, then scatter locally."""
    vertices = defaultdict(list)
    end = 0
    for length in (m, m+1):
        for cycle in range(quarter_degree):
            path = [None, *((length, cycle, i) for i in range(1, length)), None]
            for start, stop in zip(path, path[1:]):
                vertices[start].append(end)
                vertices[stop].append(end+1)
                end += 2
    walk = zeros(end)
    for ends in vertices.values():
        degree = len(ends)
        for j, i in product(ends, repeat=2):
            walk[j, i ^ 1] = (Rational(2, degree)-int(j == i))**2
    delta = Rational(2, 4*quarter_degree)
    eta = 1-2*delta
    expected = (lam**m-1+delta)*(lam**(m+1)-1+delta)-delta**2
    for length in (m, m+1):
        expected *= (lam**length + eta)**quarter_degree
        expected *= (lam**length - eta)**(quarter_degree-1)
    assert walk.charpoly(lam).all_coeffs() == Poly(expected, lam).all_coeffs()
    print(f"hub D={4*quarter_degree}, m={m}, ends={end}: characteristic polynomial exact")


def reverse_complement(word):
    return tuple(1-x for x in reversed(word))


def word_graph(m, rates):
    """Build the walk from vertex classes and the end pairing."""
    words = list(product((0, 1), repeat=m))
    index = {word: i for i, word in enumerate(words)}
    vertices = defaultdict(list)
    for word in words:
        prefix = word[:-1]
        vertices[min(prefix, reverse_complement(prefix))].append(word)
    size = len(words)
    walk = zeros(size)
    for vertex, ends in vertices.items():
        rate = rates.get(vertex, 0)
        for out, incoming in product(ends, repeat=2):
            if len(ends) == 4 and out[:-1] == incoming[:-1]:
                continue
            sign = 1 if out[-1] != incoming[-1] else -1
            probability = Rational(1, 2)*(1+sign*rate)
            walk[index[out], index[reverse_complement(incoming)]] = probability
    assert walk*ones(size, 1) == ones(size, 1)
    assert ones(1, size)*walk == ones(1, size)
    return walk


def uniform(m):
    r = Rational(7, 8)
    rates = {word: r for word in product((0, 1), repeat=m-1)}
    walk = word_graph(m, rates)
    bit = r*eye(2)+(1-r)*ones(2)/2
    words = list(product((0, 1), repeat=m))
    expected = Matrix.ones(2**m)
    for i, j in product(range(2**m), repeat=2):
        for a, b in zip(words[i], words[j]):
            expected[i, j] *= bit[a, b]
    assert walk**m == expected
    print(f"uniform m={m}, ends={2**m}: channel power exact")


def exceptional(patterns):
    m = len(next(iter(patterns))) + 1
    rates = {tuple(map(int, word)): rate for word, rate in patterns.items()}
    for a, b in product(rates, repeat=2):
        assert rates[reverse_complement(a)] == rates[a]
        assert all(a[i:] != b[:-i] for i in range(1, m-1))
    walk = word_graph(m, rates)
    mean = Rational(sum(rates.values()), 2**(m-1))
    expected = (lam - 1)*(lam**m - mean*(1-lam))*lam**(2**m-1-m)
    denominator = 2*max(rate.q if isinstance(rate, Rational) else 1 for rate in rates.values())
    integer_walk = denominator*walk
    integer_expected = Poly(expected, lam).transform(Poly(lam, lam), Poly(denominator, lam))
    assert integer_walk.charpoly(lam).all_coeffs() == integer_expected.all_coeffs()
    print(f"exceptional m={m}, A={mean}, ends={2**m}: characteristic polynomial exact")


if __name__ == "__main__":
    hub(2, 1)
    hub(3, 3)
    hub(2, 8)
    uniform(5)
    exceptional({"01": 1})
    exceptional({"0011": Rational(3, 4)})
    exceptional({"00011011": 1, "00100111": 1, "00001111": Rational(1, 2)})
