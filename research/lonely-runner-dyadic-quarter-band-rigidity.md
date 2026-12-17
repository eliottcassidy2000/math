# Rigidity and three-way obstructions for dyadic runner phase counts

Use the [physical odd-numerator grid and pair test](https://github.com/eliottcassidy2000/math/blob/8c9ec13e210c02907e91684affc4d897dd8b6f41/research/lonely-runner-dyadic-actual-phase-two-guard-simultaneous-drop.md). Let N=2^h≥16 and t=r/N²+k/N, with r odd modulo N and k modulo N. Assume all anchors (moving speeds divisible by N) are not divisible by N². A speed 4u with u odd drops its entire bad-shift capacity of four exactly when r u lies in the middle half modulo N. Call such a guard safe in phase r. Other speeds contribute to the nominal capacity B as in the pair test.

## Exact information in the phase count

Write G=(Z/N)^×/{±1}; it is cyclic of order n=N/4, with generator 5. Indeed v₂(5^(2^i)−1)=i+2 by squaring, and every power of 5 is 1 mod 4, so quotienting by −1 preserves its order. The unique involution c is the class of 1+N/2. On G let f=+1 in the middle half and −1 outside. Multiplying by c translates odd residues by N/2, so f(cr)=−f(r).

For a guard multiplicity vector m:G→Z≥0 and M=sum m, let C(r) be the number of safe guards. Then 2C(r)−M=Σ_u m(u)f(ru). The kernel of this signed phase map over Q consists **exactly** of the multiplicities symmetric under c. More generally the full count profile determines M and all differences m(u)−m(cu); two guard banks have identical profiles if and only if those data agree.

To prove it, write F(X)=Σ_(i=0)^(n/2−1) f(5^i) X^i. The full sign polynomial is (1−X^(n/2))F(X). Its evaluations vanish on characters with c-value +1. All characters with c-value −1 evaluate at primitive n-th roots: their minimal polynomial over Q is Φ_n=X^(n/2)+1, so none can annihilate the nonzero polynomial F of smaller degree. The phase map is circular convolution with the multiplicity vector reversed, so its kernel comprises exactly the +1 eigenspace of c. The mean C(r) is M/2 and recovers the total. This is a characteristic-zero observation: reducing the signed matrix entrywise modulo two makes it all ones, not a full-rank observation on the odd half.

Consequently some phase clears ceil(M/2) guards; for even M with any unbalanced opposing pair, some clears at least M/2+1. The resulting sufficient lonely-time test is B−4D<N, with D given by either guarantee. The even-M gain of one is sharp knowing only imbalance: take (M−2)/2 opposite pairs plus two copies of a single guard class, using distinct speeds in each class when needed. Balanced pairs themselves can never clear more than M/2.

## An exact three-way test, and a sharp failure of pairwise feasibility

For a named triple, let I_ij count phases in G where both i and j are safe. The number of phases where all three are safe is

    (I_12 + I_13 + I_23 − n/2)/2.

In each antipodal pair, the number safe flips from a to 3−a. If a is 0 or 3, the total of pair successes over the two phases is 3 and exactly one phase succeeds on all three. If a is 1 or 2, the total of pair successes is 1 and no phase succeeds on all three. This proves the formula. Thus quantitative pair overlaps suffice, but their mere nonvanishing does not. At N=32 the guards 4,12,36 have pair counts (1,2,1) over n=8 and zero common phase. This is the first allowed modulus exhibiting this failure: at N=16 there are two antipodal pairs of classes, so any three distinct classes contain opposite classes; when two classes coincide the pairwise criterion is enough.

A physical sixteen-runner improvement over removing any two four-capacity guards: use one stationary runner, six odd speeds 1,3,5,7,9,11, three guards 4,12,68, and anchors 16,32,48,64,80,96. The nominal capacity 24 falls to 16 on removal of two (not strict), and to 12 on removal of three. At r=7 the odd parts 1,3,17 have residues 7,5,7, so all three are safe. Directly at t=39/256 the minimum distance is 17/256, strictly greater than 1/16.

## Exact replay

    count = 0
    for N in (16, 32, 64, 128):
        R = range(1, N//2, 2)
        def safe(u):
            return {r for r in R if N//4 < (r*u)%N < 3*N//4}
        for a in R:
            for b in R:
                X, Y, Z = safe(1), safe(a), safe(b)
                assert 2*len(X&Y&Z) == len(X&Y)+len(X&Z)+len(Y&Z)-N//8
                count += 1
    assert count == 1360
    speeds = [1,3,5,7,9,11,4,12,68,16,32,48,64,80,96]
    assert min(min((39*v)%256,(-39*v)%256) for v in speeds) == 17

The rank statement concerns the vector of all phase counts, not one read per guard, and the capacity estimate is a sufficient criterion, not a full classification of lonely times. This does not solve the unrestricted Lonely Runner conjecture.
