"""Finite exact regression checks, not a proof of the asymptotic theorem."""
from itertools import product
from math import prod
import sympy as S


def check(n, m, e):
    sizes = [m]*n if isinstance(m,int) else m
    base = 1-e
    p = [None]*n
    target = [None]*n + [S.Integer(1)]
    for j in reversed(range(n)):
        t = (target[j+1]-base)/target[j+1]
        weights = [t**i for i in range(sizes[j])]
        p[j] = [w/sum(weights) for w in weights]
        target[j] = base+p[j][-1]*(target[j+1]-base)
        for k in range(sizes[j]):
            if sum(p[j][:k])*base+p[j][k]*target[j+1] != target[j]:
                raise ValueError("local equality")
    P = prod(row[-1] for row in p)
    count = 0
    for policy in product(*(range(a) for a in sizes)):
        Q = S.zeros(n,n)
        win = S.zeros(n,1)
        for j,k in enumerate(policy):
            Q[j,0] += sum(p[j][:k])
            if j == n-1:
                win[j] = p[j][k]
            else:
                Q[j,j+1] += p[j][k]
        fundamental = (S.eye(n)-Q).inv()
        success = fundamental*win
        time = fundamental*S.ones(n,1)
        if any(success[j]<target[j] or time[j]>n/P for j in range(n)):
            raise ValueError("absorbing-chain bounds")
        if all(k==a-1 for k,a in zip(policy,sizes)):
            if time[0]<1/P or success[0]!=1:
                raise ValueError("reset lower bound")
        for lam in [e, e**prod(sizes)]:
            disc = (S.eye(n)-(1-lam)*Q).inv()
            v = (1-lam)*disc*win
            d = 1-min(v)
            if max(time)*lam*(1-d)>(1-lam)*d or d>1-min(success)+lam*max(time):
                raise ValueError("discount inequalities")
        count += 1
    return count


if __name__ == '__main__':
    cases = [(n,m,S.Rational(1,b)) for n,m in [(1,2),(1,4),(2,2),(2,3),(3,2),(3,3),(4,2)] for b in (4,10,32)]
    cases.extend((len(s),s,S.Rational(1,10)) for s in [(1,2,3),(3,1,2),(2,3,4),(4,2),(2,1)])
    total = sum(check(*c) for c in cases)
    print(f"PASS: {len(cases)} games/tolerances, {total} pure stationary responses, {2*total} discount checks")
