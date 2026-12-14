# Opposite prime blocks force actual odd cells, not just repair cost

Let d=0 be the raw half-gap parity row starting at prime 3. In the prefix through primes ≤X, there are at least
```
c_0 · 2^popcount(d) · log X
```
odd entries in row d, uniformly for 0≤d≤c_1 log log X for sufficiently small absolute c_1 and large X. The bound concerns cells already odd in the true row, not the number of prime endings needed to repair it. It does not locate an odd cell at a specified column or prove Gilbreath. Even for fixed d this lower bound need not give positive density.

## A transition costs at least a whole Pascal row

Take a binary tape containing a constant block of k zeroes and, later, a constant block of k ones; the colors can be reversed. Restrict to the corridor from the start of the first block to the end of the second. Complement to make the left block zero, and extend by constants on either side. All nonzero outputs of the k-th binary difference lie in windows contained in the original corridor: any valid crossing beyond its boundaries hits only a constant k-block and a constant extension.

Use the backward difference and let B(z) be the formal series of this extended word starting at its first zero block. The series A=(1+z)B is a polynomial, since the word ends in ones. Moreover A(1)=1, by telescoping across the opposite constants. So the polynomial of the k-th differences is (1+z)^(k−1) A(z), with multiplicity exactly k−1 at z=1. Backward and forward readings simply have shifted addresses.

If a binary polynomial F has multiplicity exactly j at z=1, its weight is at least 2^popcount(j). Write F(z)=U(z²)+zV(z²)=(U+V)(z²)+(1+z)V(z²); the two displayed terms have even and odd valuations respectively (infinite if zero). For j even, U+V has multiplicity j/2 and wt F=wt U+wt V≥wt(U+V). For j odd, V has multiplicity (j−1)/2 and U+V strictly higher multiplicity than V, so U and V both have that same exact lower multiplicity. Induct, starting at j=0. This gives the claimed power of two and is sharp for the step word, since (1+z)^(k−1) has exactly that weight. Thus each opposite-block corridor forces 2^popcount(k−1) nonzero k-th differences.

## Apply on disjoint numerical scales

For actual odd primes use b_i=(p_i−1)/2 mod 2. The parity of raw half-gaps is D b, with D the forward binary difference, so row d has parity D^(d+1)b. The previous [Maynard repair application](https://github.com/eliottcassidy2000/math/commit/ae4f131d584d77b84af144ef5b25cf08d046676e) counts changed symbols, which does not by itself count odd cells. Here use the location in Maynard's proof of [Theorem 3.3, equation (6.26)](https://arxiv.org/pdf/1405.2593#page=12): his consecutive runs arise with integer base n between x and 2x and prime positions between 4n and 4n+η log x, and their length is uniform up to a small constant times log log x. Taking x=T/4 supplies a constant block of k=d+1 of each mod-4 color in [T,3T] for T sufficiently large and k below a small constant times log log T. Both colors are obtained by separate applications of the same theorem; they cannot overlap as prime-index blocks. For k=1 one can take a longer run and trim.

Use the values T=4^j with X^(1/2)≤T≤X/3. There are Ω(log X) such scales and their [T,3T] boxes are disjoint. If d≤c_1 log log X with c_1 sufficiently small, the run-length range holds uniformly across all of them, since log log T≥log log X−log 2. In each numerical box the two blocks form an opposite-color corridor of actual consecutive primes. Its windows stay within the box and do not reuse any output cell counted in another box. Summing costs gives the assertion. For instance at depth seven each such opposite-color transition forces at least eight actual odd entries.

[Atlas input: Pascal audits on Boolean downsets](https://github.com/eliottcassidy2000/abstract-structures/blob/71d916ebeeb9d9afc18ff9c10200e846fd8c5cbf/abstract-concepts/gilbreath-pascal-audit-generalized-weights.md) uses support of a whole code rather than just one reading; in this corridor instead the invariant is exact divisibility by 1+z. No cap-two or iid assumption enters. The estimate is a global obstruction to a bounded-defect row, not a bound on a fixed left-apex cone or on each short window.
