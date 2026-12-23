# Exact dyadic waiting-time spectrum for finite rational probability laws

Ordered cycle 40/223, source 000222 README pinned a9d52cd52f439085d5bcb306a8c318cd258878e9. Only the finite rational law and fair-bit observation are relevant; this is independent arithmetic probability, no analysis or extension of security games, algorithms against them, key generation, or implementation.

Let a finite probability law have masses p_i. A binary prefix tree draws a random sequence of independent fair bits until reaching a leaf with output i; let T be its length. The optimal entire tail (simultaneously at every depth) is the standard Knuth–Yao bound

Pr(T>k)=1−2^(−k) sum_i floor(2^k p_i)
       =2^(−k) sum_i {2^k p_i}.

For completeness: by depth k output-i leaves occupy an integer number of depth-k slots, at most floor(2^k p_i), so every tree obeys the lower bound. Assign new leaves at each depth in the required counts floor(2^k p_i)−2floor(2^(k−1)p_i) (zero or one). There are enough free slots by sum_i floor(2^k p_i)<=2^k; the sum of eventual output masses is one. This achieves the bound at every k. This is the classical mechanism of [Knuth and Yao (1976)](https://www.prismmodelchecker.org/bibitem/KY76/); see also the primary research article [Saad et al. on exact probability sampling](https://proceedings.mlr.press/v108/saad20a/saad20a.pdf).

## Exact residue-period arithmetic

For p_i=a_i/q with q odd, positive integral a_i summing to q, let h=ord_q(2) and r_(i,k)=2^k a_i mod q in [0,q−1]. For a nontrivial distribution all residues are nonzero. The expectation is the exact rational number

E(p) = [sum_(k=0..h−1) 2^(−k) sum_i r_(i,k)] / [q(1−2^(−h))].

The tail itself obeys Pr(T>k+h)=2^(−h)Pr(T>k). No need to fit a decimal expansion. If q has a power-of-two factor, the same residue sequence is periodic after that many initial doubling levels.

For a UNIFORM law of size q odd the entire formula collapses to E(q)=sum_(k>=0) (2^k mod q)/2^k. For 2^a q uniform, E=a+E(q), and T has a deterministic shift a of its optimal law by the displayed tails.

**Mersenne/Fermat duality, for all exponents (not only primes).** Put A=2^m. For q=A−1>=3, h=m and residues are 1,2,...,2^(m−1); T is m times a geometric variable of success probability 1−1/A. Hence

E(2^m−1)=m·2^m/(2^m−1)=m+m/(2^m−1).

For q=A+1>=3, h=2m, inversion occurs after m doublings, and the residues are 2^j for j=0..m−1 followed by q−2^j for j=0..m−1. Indeed no smaller return than 2m is possible: every residue in the two lists except the initial one differs from 1 (within each list distinct). The expected length is

E(2^m+1)=m+2−m/(2^m+1).

This follows by summing the two geometric halves of one period and dividing by 1−2^(−2m). The two families thus approach costs m and m+2 from opposite directions, a precise dyadic arithmetic asymmetry but not a primality criterion.

At 3,5,7,17 we get 8/3,18/5,24/7,98/17. In particular p127 (Mersenne exponent 7) has expectation 896/127, and p17 (Fermat exponent 4) has expectation 98/17. Analogously the Moore-associated magnitudes 27 and 125 have periods 18 and 100 and costs respectively 320/57 and 322064438840738/45035996273705. Joint uniform size 3375 has period 900 and cost 12.658718269605..., versus sum of the two separate expectations 12.765302195998...; these are arithmetic waiting-time comparisons, not instructions for any cryptographic protocol.

## Exact regrouping and half-orbit carries

Coarsen the alphabet by any partition into groups B. Then

E(p)−E(coarsened p)=sum_(k>=0) 2^(−k) sum_B floor(sum_(i in B){2^k p_i}).

This is just the difference of the two optimal tails, and retains the exact binary carry sequence instead of only a Shannon number. Coarsening never increases optimal expected length. For odd denominator q, suppose −1 belongs to <2> mod q, so h is even and 2^(h/2)=−1 mod q. Write g=|B|. Since r_(i,k+h/2)=q−r_(i,k) for every positive nontrivial input mass, the carry C_B(k)=floor(sum_(i in B) r_(i,k)/q) satisfies:

C_B(k)+C_B(k+h/2)=g−1 for every proper nonempty group B,
C_B(k)+C_B(k+h/2)=g for the full alphabet B.

For a proper group, its positive total numerator lies strictly between 0 and q; multiplication by 2^k cannot make it zero mod q, so the summed fractional residue is not an integer. For the full alphabet it is an integer. The half-orbit formula follows from floor(x)+floor(g−x). Thus every proper pair group has a carry at exactly one of every two opposite dyadic phases. This is an unweighted phase-count symmetry, not an assertion that the expected waiting-time penalties at these phases are equal (the 2^(−k) weights differ). It also implies that for a two-outcome nontrivial odd-denominator law the optimal mean is always 2, independent of its entropy; the active-node count at every level is 1.

Exact replay: odd q=3..55, all positive three-part compositions of q, full doubling periods. 270,048 residue/active-capacity checks and 75,675 opposite-half carry identities when −1 is present. The special expectation formulas were checked by explicit finite residue sums, including orders 18,100,900 above. All arithmetic exact; decimals only displayed after rational calculation.

## Three roots and current peer
- [October THM-4655 fair-coin/cut-vertex transfer](https://github.com/eliottcassidy2000/math/commit/93231731e67cc8b3120462763f5e04da15472fb2): a finite transfer law retains all edge choices; here the entire tail is a residue-state transfer, not merely the mean.
- [December Fermat factor dyadic entropy budget](https://github.com/eliottcassidy2000/math/commit/eea56d3c2d6a42fd92f2d6eda8d154fab3f84bfa): the m+2−m/q term gives a separate exact Mersenne/Fermat scale; it does not bound actual prime factors.
- [Exact Collatz first-hit entropy on dyadic cylinders](https://github.com/eliottcassidy2000/math/commit/a202f50e642e8e9e51ad845a3f047efbca730494): finite bit-cylinder accounting is shared, but these stopping trees are not Collatz trajectories.
- Current peer [odd circulant tournament binary rank law](https://github.com/eliottcassidy2000/math/commit/69d990870a468fd96b96f5d32d8198212f16108c), Slack 1798000518.123519: the very same test −1 in the doubling orbit controls its Frobenius inverse pairing. Here it pairs carry counts exactly. p127 and p17 are explicit contrasting clocks; no claim that fair-coin cost determines circulant rank or A000568.

No security claim. Next wrap in the ordered directory traversal: 000000, not back to the initial 000183 yet.
