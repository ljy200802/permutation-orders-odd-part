"""Check (5)-(6) against integer counts for 11 choices of M, n=0..32."""
from fractions import Fraction
from functools import lru_cache
from math import factorial, gcd, lcm


def counts(limit):
    """Count by order and parity, conditioning on the cycle containing label 1."""
    rows = [{(1, 0): 1}]
    for n in range(1, limit + 1):
        row = {}
        choices = 1
        for length in range(1, n + 1):
            for (order, parity), count in rows[n - length].items():
                key = (lcm(order, length), parity ^ ((length - 1) % 2))
                row[key] = row.get(key, 0) + count * choices
            choices *= n - length
        rows.append(row)
    return rows


@lru_cache(None)
def marked(r, k):
    """Enumerate marked cycles of total size r*k, grouped by multiplicity."""
    terms = []

    def add(limit, left, order, weight):
        if left == 0:
            terms.append((order, weight))
            return
        for i in range(min(left, limit), 0, -1):
            factor = weight
            for multiplicity in range(1, left // i + 1):
                factor /= r * i * multiplicity
                add(i - 1, left - i * multiplicity, lcm(order, r * i), factor)

    add(k, k, 1, Fraction(1))
    return terms


def main():
    rows = counts(32)

    @lru_cache(None)
    def A(n, m, u=1):
        num = sum((-1)**parity * count * gcd(lcm(order, u), m)
                  for (order, parity), count in rows[n].items())
        return Fraction(num, factorial(n))

    for m in (1, 3, 5, 9, 15, 27, 45, 75, 105, 315, 1125):
        for n in range(33):
            num = sum((-1)**parity * count * (order & -order) * gcd(order, m)
                      for (order, parity), count in rows[n].items())
            expected = Fraction(num, factorial(n))
            actual = A(n, m)
            for r in (2, 4, 8, 16, 32):
                actual -= (r // 2) * sum(
                    weight * A(n - r*k, m, gcd(u, m))
                    for k in range(1, n // r + 1) for u, weight in marked(r, k)
                )
            if actual != expected:
                raise ArithmeticError((n, m, actual, expected))
    print('Independent exact marked-cycle check passed for 363 (n,M) pairs.')


if __name__ == '__main__':
    main()
