# The linked spectral margin at fixed prime support

Extend [Gauss's prime-order and 5-rung constants](https://github.com/eliottcassidy2000/math/blob/9487d09275a5e08c269325d003edc88030b5017a/research/gauss-riesel-two-linked-spectral-reads-stable-shear.md#exact-leading-constant-at-prime-order). The read is the same linked frequency pair (j,2j), with frequency 1 named on the first clock and frequency arbitrary on the competing clock. Let Δ_n be the closest inequivalent pair in the sup metric. As in the predecessor’s minimum, both shears are units other than ±1: coincident lane directions would be a different, repeated-edge graph convention. A competing frequency is allowed to repeat a lane when it is imprimitive, even though its shear is nontrivial.

For any fixed finite prime support S, there is a **bounded integer test** for the leading scaled margin, uniform over the valuations defining n. Minimize
```
D = 2(r²−1)(s²−1),   2 ≤ r ≤ s,   1+q²=r²+s²,
```
with q coprime to n; for r<s require gcd(r,n)=gcd(s,n); for r=s require gcd(r,n)>1. Then n⁴Δ_n=(64/3)π⁴·min D+O_S(n⁻²). Along a sequence whose valuations at S all stabilize or tend to infinity the gcd tests on this bounded search stabilize too. A prime support alone need not determine these gcd tests if some valuations stay bounded.

| Prime support | Closest lane comparison, in principal indices | lim n⁴Δ_n / π⁴ |
|---|---|---:|
| {7} (indeed all large odd multiples of 7 coprime to 3) | (1,12) vs (8,9) | **215040** |
| {2} | (1,13) vs (7,11) | **245760** |
| {3,7} | (1,17) vs (11,13) | **860160** |

## Uniform finite search for a fixed support

There is a bounded witness uniform over every exponent vector on S. For odd n use (q,r,s)=(r²/2,r,r²/2−1) with r even. Over each odd p in S choose r avoiding 0 and roots of 2; not all residues are excluded (at p=3 only 0 is forbidden). CRT produces a fixed r≥4. If n can be even, choose r odd and (q,r,s)=((r²+3)/4,r,(r²−5)/4), with r≥7. At odd p avoid 0 and roots of 5 and −3. At 3 and 5 these conditions leave a nonzero residue by inspection, and at p≥7 at most five residues are forbidden. All q,r,s are odd and prime to S. In either case q>s≥r≥2 after reordering; the two competitors are inequivalent for sufficiently large n.

Now the compactness estimate in Gauss's proof applies uniformly: a closest pair has O(n⁻⁴) margin by the witness, so q,r,s stay bounded and the quadratic terms must match. For distinct r,s, a competing unit shear sends one principal index to the other up to sign iff their gcds with n coincide: multiplication by a unit is transitive on each fixed gcd stratum, by lifting a unit modulo n/g to a unit modulo n. When r=s and g=gcd(r,n)>1, an inequivalent competitor exists exactly when the unit fiber modulo n/g is nontrivial. Every repeated equal-square solution r is odd, since q²=2r²−1 excludes even r modulo 8. Thus g>1 guarantees at least two unit lifts (φ(n)/φ(n/g)≥2 for that odd g). The fiber over 1 contains −1 only when n/g≤2. For a nontrivial lift in that fiber, equivalence with the bounded true q would give q≡±1 mod n/g, impossible for large n. The analogous equivalences for distinct r,s require n/g to divide a fixed nonzero integer among (qr±s)/g and (qs±r)/g, and so also disappear. Taylor expansion then gives the claimed leading factor, with uniform O_S(n⁻²) error in n⁴Δ_n after selecting the minimum allowed D from the bounded list.

For the table the entire initial list through 40320 has coordinates (D;q,r,s):
```
(1152; 7,5,5), (1440; 8,4,7), (10080; 12,8,9),
(11520; 13,7,11), (20160; 18,6,17), (40320; 17,11,13).
```
It suffices to loop r,s≥2 with r≤s and (r²−1)(s²−1)≤20160 and test whether r²+s²−1 is an exact square. For odd multiples of 7 prime to 3: the earlier pairs fail the true unit test or the gcd equality, while all 2- and 3-power lane indices in the third pair are units. At powers of 2, the first possible repeat fails because 5 is a unit; the next two q are even. At support {3,7}, each of the first five pairs fails at 3 or 7, and the sixth passes.

## Different behavior without a fixed support

Along n_j=lcm(1,…,j), **n_j⁴Δ_(n_j) tends to infinity**. If a subsequence had bounded scaled margin, Gauss's compactness argument still gives bounded q,r,s on it and an exact equal-square tie. Then the only bounded unit q along this sequence is 1, which is too small to satisfy 1+q²=r²+s² with r,s≥2. So the n⁻⁴ lower bound is universal but an upper bound with a universal constant is not. None of this predicts a limit for arbitrary growing support, a first return-moment bound, or a covering system for Riesel numbers.
