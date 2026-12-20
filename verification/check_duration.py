"""Exact finite checks of the Purgatory duration formula and the (2,1,3) example. Python standard library."""
from fractions import Fraction as F
from itertools import product
from math import prod


def check(rows):
    # Compute the suffix formula directly, then test all opposing actions.
    q = [r[-1] for r in rows]
    B = sum(1 / prod(q[j:]) for j in range(len(q)))
    w = [F(0)] * (len(q) + 1)
    for j in reversed(range(len(q))):
        w[j] = 1 + (1 - q[j]) * B + q[j] * w[j+1]
    if w[0] != B or any(a <= b for a,b in zip(w,w[1:])):
        raise ValueError("duration recursion")
    for j,r in enumerate(rows):
        for a in range(len(r)):
            value = 1 + sum(r[:a])*w[0] + r[a]*w[j+1]
            if value > w[j] or (a == len(r)-1 and value != w[j]):
                raise ValueError("duration Bellman bound")
    return w[:-1]


if __name__ == "__main__":
    x = ((F(27,28),F(1,28)),(F(1),),(F(9,13),F(3,13),F(1,13)))
    w = check(x)
    v = [F(243,364),F(9,13),F(9,13),F(1)]
    if w != [390,362,361]:
        raise ValueError(w)
    for j,r in enumerate(x):
        gains = [sum(r[:a])*v[0]+r[a]*v[j+1] for a in range(len(r))]
        if min(gains) != v[j] or gains[0] != v[j]:
            raise ValueError("win probability Bellman bound")
    print("PASS: (2,1,3), L =",1-min(v),"B =",w[0],"delays =",list(map(int,w)))
    # Denominator four, including zeros and nonmonotone distributions.
    choices = [tuple(F(i,4) for i in r) for m in range(1,4)
               for r in product(range(5),repeat=m) if sum(r)==4 and r[-1]>0]
    count = 0
    for n in range(1,4):
        for rows in product(choices,repeat=n):
            check(rows)
            count += 1
    print("PASS:",count,"stationary policies, all opposing action rows")
