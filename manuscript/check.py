"""Exact arithmetic checks of the cubic trace defect on finite sets."""
from fractions import Fraction
from itertools import combinations, product
from math import comb, prod


COMPOSITIONS = [(p, q, 3 - p - q) for p in range(4) for q in range(4 - p)]


def defect(x, y, z):
    return sum(x**p * y**q * z**r for p, q, r in COMPOSITIONS) - 10*x*y*z


def kernel(x, y, z):
    denominator = (x+y)*(y+z)*(z+x)
    correction = (Fraction(2*(x*y+y*z+z*x), denominator) if denominator
                  else Fraction(2, x+y+z) if x+y+z else 0)
    return x+2*(y+z)-correction*(y-z)**2


def decomposed(x, y, z):
    if not x:
        return Fraction(8*y*z, y+z) if y+z else 0
    rank_one = Fraction(x*(x+3*y)*(x+3*z), (x+y)*(x+z))
    return rank_one + (Fraction(8*y*y*z*z, (x+y)*(x+z)*(y+z)) if y+z else 0)


def multiply(first, second):
    return [[sum(u*v for u, v in zip(row, column)) for column in zip(*second)] for row in first]


def traced_word(first, second, positions, length=6):
    size = len(first)
    result = [[int(row == col) for col in range(size)] for row in range(size)]
    for place in range(length):
        result = multiply(result, second if place in positions else first)
    return sum(result[i][i] for i in range(size))


def main():
    triples = 0
    for x, y, z in product(range(9), repeat=3):
        assert kernel(x, y, z) == decomposed(x, y, z)
        rotations = ((x, y, z), (y, z, x), (z, x, y))
        assert defect(x, y, z) == sum((v-u)*(w-u)*kernel(u, v, w) for u, v, w in rotations)
        triples += 1
    pairs = 0
    for size, shift in product(range(1, 7), range(4)):
        a = [(i+shift) % 4 for i in range(size)]
        first = [[a[i] if i == j else 0 for j in range(size)] for i in range(size)]
        factor = [[(3*i+2*k+i*k+shift) % 7 - 3 for k in range(max(1, size-1))]
                  for i in range(size)]
        second = multiply(factor, list(zip(*factor)))
        traces = sum(traced_word(first, second, positions) for positions in combinations(range(6), 3))
        alternate = traced_word(first, second, (1, 3, 5))
        actual_defect = Fraction(traces, 2)-10*alternate
        walk_defect = 0
        for i, j, k in product(range(size), repeat=3):
            walk_defect += (3 * prod((second[i][j], second[j][k], second[k][i]))
                            * (a[j]-a[i])*(a[k]-a[i])*kernel(a[i], a[j], a[k]))
        assert actual_defect == walk_defect and actual_defect >= 0
        commute = all((a[row]-a[col])*second[row][col] == 0
                      for row, col in product(range(size), repeat=2))
        assert (actual_defect == 0) == commute
        pinched = [[entry if a[row] == a[col] else 0 for col, entry in enumerate(second[row])]
                   for row in range(size)]
        pinched_trace = traced_word(first, pinched, (1, 3, 5))
        assert Fraction(traces, 20) >= pinched_trace
        assert (Fraction(traces, 20) == pinched_trace) == commute
        pairs += 1
    grouped = 0
    for size, count, offset in product(range(3, 6), range(1, 7), range(2)):
        roots = [(index+offset) % 2 + offset for index in range(size)]
        first = [[roots[row]**3 if row == col else 0 for col in range(size)]
                 for row in range(size)]
        factor = [[(3*row+2*col+row*col+count) % 7 - 3 for col in range(size-1)]
                  for row in range(size)]
        second = multiply(factor, list(zip(*factor)))
        length = count+3
        mean = Fraction(sum(traced_word(first, second, positions, length)
                            for positions in combinations(range(length), 3)), comb(length, 3))
        spread = [[roots[row]**count*entry for entry in second[row]]
                  for row in range(size)]
        cube = multiply(multiply(spread, spread), spread)
        assert mean >= sum(cube[index][index] for index in range(size))
        pinched = [[entry if roots[row] == roots[col] else 0
                    for col, entry in enumerate(spread[row])] for row in range(size)]
        cube = multiply(multiply(pinched, pinched), pinched)
        assert mean >= sum(cube[index][index] for index in range(size))
        grouped += 1
    print(f'Cubic coefficient identities: {triples} triples in {{0,...,8}}^3.')
    print(f'Cubic defect, pinching and commutation: {pairs} real positive semidefinite pairs in sizes 1–6.')
    print(f'Two-eigenvalue trace-power and pinching bounds: {grouped} cases in sizes 3–5, with n in {{1,...,6}}.')


if __name__ == '__main__':
    main()
