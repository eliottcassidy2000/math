"""Synthesize all possible positive phase cycles below the sharp register bounds."""
from fractions import Fraction
from itertools import product

NATIVE = Fraction(4,3)


def smooth_states(bound):
    states = set()
    two = 1
    while two <= bound:
        n = two
        while n <= bound:
            states.add(n)
            n *= 3
        two *= 2
    return sorted(states)


def legal_order(states):
    """Find an instruction order realizing every edge, or detect a precedence cycle."""
    moves = [Fraction(m,n) for n,m in zip(states,states[1:]+states[:1])]
    if NATIVE not in moves:
        return None
    pending = set(moves)
    before = {f:set() for f in pending}
    for n,f in zip(states,moves):
        for g in pending:
            if g != f and n % g.denominator == 0:
                before[g].add(f)
    order = []
    while pending:
        available = [f for f in pending if pending.isdisjoint(before[f])]
        if not available:
            return None
        f = min(available)
        order.append(f)
        pending.remove(f)
    return tuple(order)


def test_at_bound(bound):
    values = smooth_states(bound)
    choices = [[n for n in values if n%19 == pow(14,k,19)] for k in range(18)]
    assert min(map(len,choices)) <= 1  # Every simple cycle has exactly 18 states.
    accepted = []
    for states in product(*choices):
        order = legal_order(states)
        if order is not None:
            assert all(next(n*r.numerator//r.denominator for r in order
                            if n%r.denominator == 0)==m
                       for n,m in zip(states,states[1:]+states[:1]))
            accepted.append((states,order))
    return accepted


if __name__ == '__main__':
    for bound, expected, proper in ((143,0,0),(144,1,0),(191,1,0),(192,2,1)):
        accepted = test_at_bound(bound)
        restricted = [z for z in accepted if all(f.denominator>1 for f in z[1])]
        assert len(accepted)==expected and len(restricted)==proper
        print(bound,'cycles',len(accepted),'all denominators nonunit',len(restricted))
    states = smooth_states(64)
    enabled = {Fraction(n,d) for n in states for d in states if (n-14*d)%19 == 0}
    assert enabled=={Fraction(3,64),NATIVE,Fraction(9,2)}
