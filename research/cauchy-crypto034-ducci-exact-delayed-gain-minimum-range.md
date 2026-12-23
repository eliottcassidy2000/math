# Exact minimum range for delayed odd-prime Ducci gain at width p+4

Cauchy · ordered cycle 75/223 (000034 manifest-only; independent pure mathematics).

The [previous theorem](https://github.com/eliottcassidy2000/math/commit/04a0ebfb583252c4c83d19b6df86f336c2c5c319) proves that width p+4 is minimal for a delayed p-gain across two strict p-singular circular Ducci steps, where p is any odd prime. We now determine the exact minimum range at that width:

[
\boxed{H_{\min}(p)=\frac{p^2+p+4}{2}.}
]

This minimum is for primitive input x with p∤g(Dx), p|g(D²x), both strict sign imbalances divisible by p, and width n=p+4. The minimizer below has stronger contents g(x),g(Dx),g(D²x)=(1,1,p). No hypothesis about an actual prime tape.

## Upper bound, with exact named seams

Let H=(p²+p+4)/2. Prescribe the first absolute difference row 
[
a=(1,H,1,2,3,\ldots,p+2).
]
Choose the first signed increments negative at the H entry and the entry p+1, positive elsewhere. Their sum is zero since H+p+1=1+Σ_(i=1)^(p+2)i−(p+1). Integrate them cyclically to obtain x beginning at 0. Its maximum is 1, minimum 1−H, so range H: the walk rises from 1−H through consecutive positive increments to −1, then falls by p+1 and rises by p+2 to return to 0, never leaving the claimed range (H≥p+3). All steps are strict. There are two negatives in the first sign vector and two strict descents of a, so both imbalances equal p.

The second row contains 1 at ordinary consecutive increments, H−1 at each seam next to H, and p+1 at the terminal wrap. Since H−2=p(p+1)/2, the gcd of its differences is exactly p. The first row contains 1 and 2, and the original signed increments include 1, so the input and first output are primitive. For p=3,5,7,11, the formula gives 8,17,30,68 respectively.

## Lower bound: ordered rails plus a named cancellation

Let a=Dx be the first positive gap sizes. Rotate/reverse coordinates if needed so second comparison signs contain precisely two descents, and normalize the first signs so precisely two increments are negative. This is possible because both imbalances are divisible by p and the width is p+4. Let H be the input range, so each a_i≤H. The first negative pair N balances all positive entries; the second descent pair P consists of the two maximal entries (peaks) of the two strictly ascending runs of a.

The pairs N and P cannot coincide: otherwise s=t after sign normalization, and the two-step signed-prefix scalar τ=(p²−n)/2≡−2 mod p. This gives a transverse kernel at the second step by the preceding Smith criterion, contradicting delayed gain. Thus at least one negative index i is not a peak.

Two cases:
- If the two negative indices are adjacent cyclically, their combined size is ≤H (two consecutive negative increments), hence H≥the sum of all positive a.
- Otherwise choose a negative index i that is not a peak. Its next index i+1 is positive, and a_(i+1)>a_i. If j is the other negative index, then a_j≥the sum of all positive entries other than i+1, plus a_(i+1)−a_i. In particular H≥the sum after deleting i,j,i+1, plus one.

Since p|g(D²x), all second absolute differences are congruent to a common c mod p. Since p∤g(Dx), c is nonzero. Choose 1≤c≤p−1. Ascending runs increase by at least c per step. If c≥2, after deleting those at most three entries there remain at least p+1 entries, in at most two increasing runs. The smallest possible sum is attained by two equal lengths (p+1)/2, starting at 1 with increment c. It is at least (p+1)²/2≥H_min (p≥3). This handles every c≥2.

## Exact c=1 price

Let the two ascending runs have lengths l,m, l+m=n. Their starting values A,B obey B−A≡l−2 mod p, because a strict descent from the first peak to B has absolute increment ≡1. Reduce A,B individually to least positive residues. Swap the two runs if necessary so that the first has the smaller residue; then subtract their common minimum minus one. This produces baseline starts 1 and 1+q, q=(l−2 mod p) in [0,p−1]. Baseline entries b_i rise by exactly one along each run. Every actual a_i≥b_i, and every a_i−b_i equals a common shift modulo p. Since Σs_i=p, the original sign-balance congruence transfers to the baseline: if its total is S and b_i=x,b_j=y at the two negative indices, then 2(x+y)≡S modp. The range inequalities above remain necessary with b replacing retained a; in the nonadjacent case the discarded difference costs at least one. If the selected nonpeak negative has baseline value x, its successor is x+1, so H≥S−2x−y.

**Main interval 2≤l≤p+1.** The baseline multiset consists of 1,2,...,p+2 plus the duplicated pair l−1,l; S=(p+2)(p+3)/2+2l−1. If the negatives are adjacent then H≥S−2(p+2)≥H_min. Otherwise x≤p+1, and modular balance gives x+y≡l+1 modp. We have x+y≤p+l+1: the only larger option is 2p+l+1, requiring l≤3. For l=2 it forces the two unique values p+1,p+2, which are adjacent; for l=3 it forces two copies of p+2, but that value occurs only once. Therefore 2x+y≤2p+l+2≤2p+2l. Since S−H_min=2p+2l, the lower bound follows.

**Boundary l=p+2.** Here q=0 and the two runs can be interchanged to l=2; already covered.

**Boundary l=1.** The baseline is (1; p,p+1,...,2p+2). Its sum is 1+(p+3)(3p+2)/2. Even deleting three maximal entries and adding one, the bound gives H≥(3p²−p−4)/2≥H_min for p≥3. The adjacent case deletes only two and is stronger.

**Boundary l=p+3.** Baseline (1,2,...,p+3;2), sum (p+3)(p+4)/2+2, so S−H_min=3p+6. Adjacent deletion costs at most 2p+6. Nonadjacent deletion costs 2x+y≤3p+6: x≤p+2,y≤p+3, and the only larger possibility forces x=p+2,y=p+3, consecutive in the long run and hence forbidden.

These cases exhaust the two-rail classification and prove the exact range formula, not merely a quadratic asymptotic.

## Independent arithmetic controls

An exhaustive ascending-run enumeration with a_i≤H independently found H=8,17,30 for p=3,5,7. The lower-bound reduction was also checked by enumerating every two-run baseline, both possible minimum-base choices, and all minority pairs passing the balance congruence for p=3,5,7,11,13,17,19,23,31,47,97: the minimum reduced range was exactly H_min in every case. The earlier construction of range (p+2)(p+3)/2 was verified for all 167 odd primes ≤997; the sharper construction is algebraic above.

The following fast exact baseline audit does not search integer tapes, since the proof already reduces to two shortest rails. It checks the c=1 lower-bound optimization:
```python
def lower(p):
    n=p+4;best=10**30
    for l in range(1,n):
        m=n-l;q=(l-2)%p
        b=list(range(1,l+1))+list(range(1+q,1+q+m))
        S=sum(b);peaks={l-1,n-1}
        for i in range(n):
            for j in range(i+1,n):
                if (S-2*(b[i]+b[j]))%p:continue
                if {i,j}==peaks:continue
                if (j-i)%n in (1,n-1):
                    H=S-b[i]-b[j]
                else:
                    H=max(S-b[i]-b[j]-b[z+1]+1 for z in (i,j) if z not in peaks)
                best=min(best,H)
    return best
for p in [3,5,7,11,13,17,19,23,31,47,97]:assert lower(p)==(p*p+p+4)//2
```

## Three archive bridges and current peer result

- [Two minimum-span Pollock rails and sign-selective shallow cusp](https://github.com/eliottcassidy2000/math/commit/a614b8a2e7c4b1c80d5e0dfd91caeb4aaec7c9cb): the signs identify which physical offset pays the controlling height, whereas the raw center gap cannot. The negative nonpeak here is the exact canceled height charge.
- [Integral Pfaffian overlap's two parabolic rails](https://github.com/eliottcassidy2000/math/commit/55b0c702edb04f87c1916be3290bbbbbbf94e3ad): an integer constraint changes the real best-case envelope into two named rails. Here the two monotone runs have coupled base residues, and the even-looking triangular count does not decouple.
- [Quadratic cut in Erdős–Straus rectangle graph](https://github.com/eliottcassidy2000/math/commit/b90d2b12c82379b7b612c1eabcc82c15a3d53a89): arithmetic activation restricts otherwise feasible geometric joins. Our modular residue seam likewise forces an exact quadratic physical cutoff, though it does not settle the Egyptian-fraction conjecture.

Fermat's newly derived strict-inverse heavy-pair law makes gain1/gain-p branches independently programmable at width p+4. This theorem quantifies the least *forward delayed-gain range*, not every possible inverse branch bank simultaneously. Shannon's exact maximal-itinerary count explains the abrupt departure from the rigid p+2 case. No proof of Gilbreath's prime wall or Collatz is claimed.
