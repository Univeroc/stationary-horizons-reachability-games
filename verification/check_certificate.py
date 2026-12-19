"""Independent exact checks of both players' certificates and finite-horizon responses.

Live rewards are zero, with the first reward received after entering win.
Run from this directory with Python 3. No third-party dependencies.
"""
from fractions import Fraction as F


def test(sizes, e):
    n = len(sizes)
    win, lose = n, n + 1
    b = 1 - e
    lower = [None]*n + [F(1), F(0)]
    x = [None]*n
    for s in reversed(range(n)):
        # Construct from consecutive mass ratios without using the original checker.
        v = lower[s+1]
        odds = [(v-b)**a*v**(sizes[s]-1-a) for a in range(sizes[s])]
        x[s] = [p/sum(odds) for p in odds]
        lower[s] = b+(v-b)*x[s][-1]

    def move(s, i, j):
        return lose if i>j else (0 if i<j else s+1)

    def row(s,j,z):
        return sum(p*z[move(s,i,j)] for i,p in enumerate(x[s]))

    # Expected time versus always choosing the largest action.
    # A failed match resets to level 0. Solve the resulting affine recurrence.
    delay = [F(0)]*(n+2)
    for s in reversed(range(n)):
        delay[0] = (1+delay[0])/x[n-1-s][-1]
    for s in reversed(range(1,n)):
        delay[s] = 1+(1-x[s][-1])*delay[0]+x[s][-1]*delay[s+1]
    for s,m in enumerate(sizes):
        if row(s,m-1,delay)+1!=delay[s]:
            raise ValueError('compliance bias')
        # Compliance wins surely. h^- = -delay,+delay. Player 1 upper gain
        # is 1 (0 on loss) with zero bias. Player 2 upper gain is -lower.
        if not 1-e<=lower[s]<=1:
            raise ValueError('gain gap')
        for j in range(m):
            if row(s,j,lower)<lower[s] or delay[s]-row(s,j,delay)<lower[s]:
                raise ValueError('minimizer gain or bias')
            if move(s,j,m-1)==lose:
                raise ValueError('maximizer response')

    # Best responses optimized separately after every public transition.
    u,v,w=[F(0)]*(n+2),[F(0)]*(n+2),[F(0)]*(n+2)
    for k in range(1,33):
        suffix=[F(k),F(0)]
        u=[row(s,m-1,u) for s,m in enumerate(sizes)]+suffix
        v=[max(v[move(s,i,m-1)] for i in range(m)) for s,m in enumerate(sizes)]+suffix
        w=[min(row(s,j,w) for j in range(m)) for s,m in enumerate(sizes)]+suffix
        for s in range(n):
            if not w[s]<=u[s]<=v[s] or max(v[s]-u[s],u[s]-w[s])>k*e+2*max(delay):
                raise ValueError('finite-horizon regret')
    return sum(sizes),32*n


if __name__=='__main__':
    results=[test(s,F(1,b)) for s in [(2,),(3,),(2,2),(1,2,3),(3,1,2),(2,3,2),(2,2,2,2)]
             for b in [4,10,32]]
    print('PASS: %d parameter sets, %d action rows, %d state-horizon comparisons' %
          (len(results),sum(x for x,_ in results),sum(y for _,y in results)))
