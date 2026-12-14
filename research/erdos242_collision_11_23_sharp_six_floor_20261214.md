# The first hard-phase collision has a sharp six-representation floor

**Unconditional.** Let P>23 be a prime, P ≡ 1 (mod 840) and P ≡ −1 (mod 11·23). In the row X=(P+23)/4 of [Erdős–Straus, #242](https://www.erdosproblems.com/242), there are at least **six** unordered pairs of remaining denominators. This is attained at P=383041. More generally, write X=2^h 3^u 11^v W with gcd(W,66)=1. All three valuations are positive, and if W>1 the explicit bound below uses the whole valuation box. Under Dickson the latter is sharp infinitely often at every fixed positive (h,u,v). No global claim for #242.

The trigger was [Euler’s exact count on the divisor phase](https://github.com/eliottcassidy2000/abstract-structures/commit/47cdee7ce4d4ab383f2867e0f17a58d875dc71b4), read with the atlas’s [companion overlap](https://github.com/eliottcassidy2000/abstract-structures/blob/dfe78048a0e8d70b5809e2df1e37e0f89748c442/abstract-concepts/erdos242-pplus1-companion-overlap.md). Ramanujan independently singled out the forced 2,3,11 factors while this proof was being checked. Distinction here: the floor applies to *arbitrary* residual cofactor, not just a programmed family.

## The finite box

For N=PX, factor (23Y−N)(23Z−N)=N². A positive D|N² has D/N ≡ −1 mod 23 exactly when both factors D and N²/D give integral denominators. They exceed X, since P>23. Inversion is fixed-point free on this congruence, so divide by two. Modulo 23, the generator 11 has powers 11^10=2, 11^14=3, 11^11=−1. Since 4X≡−1, the exponent of X is 13. The previous paragraph’s valuation restrictions follow from P+23 ≡ 0 mod 8,3,11.

For W>1, allow centered exponents x on P, y on 2, w on 3, j on 11, z on W. Use x,z in [−1,1], y in [−h,h], w in [−u,u], j in [−v,v], with all endpoints included. This maps injectively to divisors even for composite W, because the five supports are pairwise disjoint. The exact count provided by this box is
```
C(h,u,v) = 1/2 * #{ 11x + 10y + 14w + j + (13−10h−14u−v)z ≡ 11 (mod 22) }.
```
If W is prime this is the full count. A second, fixed-size box always embeds too: replace W in the (1,1,1) box by X/66. Its exponent can still be recovered using any prime dividing W; after it is recovered so can the other exponents. Its valid divisors number twelve. By z=-1,0,1 the numbers are (4,4,4); their total gives six. The congruence check takes only 243 points.

If W=1, let B(h,u,v) count the same congruence with z=0. It is the full count, is coordinatewise nondecreasing, and takes values 7,9,8 at (7,1,1),(1,7,1),(1,1,7). Thus a counterexample to the six floor lies in [1,6]^3. Among triples there with B<6 and 10h+14u+v≡13 mod22, the only one is (2,1,1). It gives X=132, P=505, not prime. The finite check is below. In the actual example P=383041, X=95766=66·1451 with 1451 prime, so the six floor is sharp.

## Conditional sharpness and the next problem

Fix h,u,v≥1. Pick P mod 2^(h+3), 3^(u+1), 11^(v+1) to force those exact valuations of X=(P+23)/4; the first automatically gives P≡1 mod 8 and the second P≡1 mod 3. Freeze P≡1 at 5 and 7, and P≡−1 at 23. If M is the resulting CRT period, both P=a+Mt and W=(a+Mt+23)/(4·2^h3^u11^v) are integral affine forms. At primes dividing M both give nonzero residues, since P+23≡24 mod5,7, and the exact-valuation residues and the mod-23 residue are units in their respective normalized coordinates. At every other prime there are at most two forbidden roots, fewer than the prime. By the [Dickson–Hardy–Littlewood prime-tuples conjecture](https://par.nsf.gov/servlets/purl/10527571#page=1), both forms are prime infinitely often. Thus C is the sharp guaranteed bound on its nonsmooth valuation slice, conditionally on Dickson. The six floor and its attained witness do not use Dickson. A useful next problem is the exact joint support of the two collision endpoints, including shared valuations before asking for two independent count prescriptions.

## Archive transfers and replay

* [March tournament fingerprints](https://github.com/eliottcassidy2000/math/blob/c44609f7ea32f0faf132d86f7b5d2e8769c501ce/04-computation/tournament_toys_s315.py): a compact observation is not the object. Here a residue label is a fingerprint, not a divisor identity. The retained outside prime reconstructs z and prevents spurious count collapses.
* [August Rule 30 integral lift](https://github.com/eliottcassidy2000/math/blob/f044e266f0b1cd2ad33211fd812f144394d348fe/.scratch/rule30_lattice_audit_20260823/REPORT.md): keep kernel and lift data separate from the projected profile. That prompted a separate treatment of W=1, where the fifth direction really vanishes.
* [November Collatz ghost branch in Chan–Pak](https://github.com/eliottcassidy2000/math/blob/94881c20c543661fe11fd318bea168dabf4a1a25/05-knowledge/results/chanpak_waves_20261113/README.md#wave-11-the-six-lens-and-the-collatz-ghosts): the use of ±1 branches transfers as the inversion symmetry, but a schoolbook branch count cannot ignore which branches survive the arithmetic condition. At 23 all three z values contribute four directed reads for the first box. This does not transfer prime-tuple admissibility or Hamiltonian realization.

```python
from itertools import product

def reads(h,u,v,Z):
    return [sum((11*x+10*y+14*w+j+(13-10*h-14*u-v)*z-11)%22 == 0
                for x,y,w,j in product(range(-1,2),range(-h,h+1),
                                       range(-u,u+1),range(-v,v+1)))
            for z in Z]

assert reads(1,1,1,range(-1,2)) == [4,4,4]
assert [sum(reads(*q,[0]))//2 for q in [(7,1,1),(1,7,1),(1,1,7)]] == [7,9,8]
assert [q for q in product(range(1,7),repeat=3)
        if (10*q[0]+14*q[1]+q[2])%22 == 13 and sum(reads(*q,[0])) < 12] == [(2,1,1)]
```

Independent scan by convolution of ordinary divisor residues (no centered-box formula for the full count): 37 qualifying primes below 30 million, least count six, and equality with C at exactly 28 (all 28 had prime W). First progression class was P≡170521 mod212520. This scan is corroboration, not the proof.
