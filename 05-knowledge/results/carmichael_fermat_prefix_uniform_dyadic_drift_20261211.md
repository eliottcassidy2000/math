# A uniform bound on multiplicity loss along Carmichael dyadic towers

Let \(A(m)=|\{n\ge1:\varphi(n)=m\}|\), with zero at nontotients, and write \(m=2^kD\) with \(D\) odd. Let \(j\) be the length of the initial segment of \((3,5,17,257,65537)\) none of whose members divides \(D\): stop at the first divisor, or at \(j=5\). Put \(B=2^j\).

**Uniform dyadic drift theorem.** For every \(h\ge0\),
\[
 A(2^h m)\ \ge\ \left\lceil\frac{B}{B+1}A(m)\right\rceil .
\]
Thus the factor is \(2/3\) if \(3\nmid D\), \(4/5\) if also \(5\nmid D\), and \(32/33\) if all five are absent. The shift \(h\) is arbitrary, not one step or a bound compounded over successive shifts. The \(j=5\) constant is sharp at \(m=2^{31},h=1\), using the classical Fermat hole. This does not prove that multiplicity always grows, or resolve [Carmichael's conjecture](https://conjectures.io/problems/carmichaeltotient-charmichaeltotient).

The proof reuses the archive's exact [Fermat-switch normalization](https://github.com/eliottcassidy2000/math/commit/4d58e98d30c852af067a5be95c7f337cd7fff1c1), in a form that does not assume squarefree \(D\) or use any square-to-prime substitutions. Unlike a lower bank built from the minimum-grade preimage, the conclusion compares **the full multiplicities at any two ordered grades**.

## Group by a core, then count completed blocks

Take the odd part \(x\) of a preimage. Delete each of the five listed Fermat primes that occurs to exponent exactly one. The remaining odd core \(x_0\) has the same odd part \(D\) of its totient, because every deleted prime has predecessor a power of 2. Any listed prime absent from \(x_0\) can conversely be reinserted once, while the primes retained in the core have exponent at least two and cannot be inserted again within that core's class. This gives disjoint classes, one for every core, independent of the two-adic grade of the target. Denote the grade of \(\varphi(x_0)\) by \(g\), and let \(S\) be the optional Fermat primes for this core.

The grade weights of these options are distinct powers \(1,2,4,8,16\), so every achievable subset weight is unique. Write \(b_S(t)\) for its indicator, zero at negative \(t\), and \(C_S(t)=\sum_{u\le t}b_S(u)\). The exact contribution at target grade \(k\) is
\[
 f_S(k-g)=C_S(k-g)+b_S(k-g).
\]
Indeed a subset of smaller weight gives one way to fill the remaining positive grade with a power of 2, whereas a subset hitting the grade exactly gives two choices, odd or doubled. This is the only source of an extra completion.

Every prime in the omitted prefix is optional in **every** core, since its square in a core would put that prime into \(D\). Thus the subset weights are disjoint complete blocks \(\{v,\ldots,v+B-1\}\), one for each achievable subset weight \(v\) of the optional higher bits. All \(v\) are multiples of \(B\). The count \(C_S\) never decreases. A strict fall of \(f_S(t+h)\) below \(f_S(t)\) is possible only if \(t\) was a subset weight, no new subset weight enters by \(t+h\), and \(t+h\) itself is not a weight. For positive \(h\) this forces \(t\) to be the last point of a block. Then \(C_S(t)\ge B\), and the fall is exactly from \(C_S(t)+1\) to \(C_S(t)\), at worst from \(B+1\) to \(B\). Summing this termwise ratio over the finitely many cores active up to the later grade gives the theorem. Cores newly entering at the later grade only improve it.

A strict aggregate drop can thus come only from cores at a finished-block boundary. In a case of equality in the *unrounded* positive ratio, every earlier active core is at the end of its first block and has no new subset weight by the later grade; there can be no newly arriving core. These are necessary and sufficient for equality because every earlier positive contribution obeys the same inequality termwise.

## Exact drop ledger when all five primes are absent

If \(\gcd(D,3\cdot5\cdot17\cdot257\cdot65537)=1\), all cores have identical response:
\[
 f(t)=0\ (t<0),\qquad f(t)=t+2\ (0\le t<32),\qquad f(t)=32\ (t\ge32).
\]
Let \(g_k(D)\) be the number of normalized cores beginning at grade \(k\). Then the one-step drop ledger is
\[
 A(2^kD)-A(2^{k-1}D)
  =2g_k(D)+\sum_{i=1}^{31}g_{k-i}(D)-g_{k-32}(D).
\]
Consequently if \(a\) is the first occupied grade for this \(D\), the full multiplicity strictly increases at every step from \(a\) through \(a+31\). Afterward each negative term corresponds to an actual core that entered exactly 32 grades earlier, and it can be offset by younger cores. More generally at any shift \(h\ge32\), the later multiplicity is at least 32 times the number of cores already active at the original grade. If \(D=1\) the only core through grade 32 is 1: an odd prime with predecessor a power of two must have a power-of-two weight, and \(2^{32}+1=641\cdot6700417\) is composite. This is the [archived sharp 33-to-32 example](https://github.com/eliottcassidy2000/math/commit/5a33d4f133900585423f65ef20b624ebd33ddefe); the new ratio makes it an extremizer for the entire omitted-five class.

## Verification and boundaries

A separate integer totient sieve matched the core formula at every target \(\le100000\), including 20,254 occupied targets and 35,153 normalized cores, and checked 22,323 positive dyadic comparisons within that range. For completeness of the replay, an odd preimage in this range has at most six distinct odd primes: the first seven already have product of predecessors exceeding 100,000. Hence its ratio \(x/\varphi(x)\) is at most the product of the first six odd factors \(p/(p-1)<3\), and allowing the factor 2 makes each entire preimage \(<600000\). No one-step falls appeared below that target cutoff; the analytic sharp example is much larger.

The distinction between **growth by a power of two** and [Cauchy's odd prime-power persistent frontier](https://github.com/eliottcassidy2000/math/commit/603e6b760bcea7919191f6fa6ba569d77777c5be) matters: in the latter, omitted-row equality slices can disappear altogether, while in this dyadic comparison the ordinary cumulative response persists and only one exact-grade completion can drop within each core. The theorem provides no comparable ratio for odd multipliers. For \(j\ge1\), starting from the first occupied grade (which has an odd preimage and its double), this ratio rules out singleton fibers on that dyadic tower. This implication is not offered as a new necessary condition for a counterexample: the classical [forced-square method as used by Ford](https://www.ford126.web.illinois.edu/wwwpapers/recurs.pdf) already gives much stronger restrictions. The new claim is a quantitative bound on the loss of **arbitrary** multiplicities, not a counterexample size bound.

## Extending the ratio when small Fermat primes occur in the odd target

There is a separate extension in the setting of the cited Cauchy normalization: assume \(v_3(D),v_5(D),v_{17}(D)\le1\), with no restriction on the remaining odd part. Then **\(A(2^h m)\ge(8/9)A(m)\)** for every \(h\ge0\), even if all of \(3,5,17\) divide \(D\). If also \(257\nmid D\) and \(65537\nmid D\), the uniform factor improves to **\(10/11\)**. Combine these with the omitted-prefix theorem by taking whichever is stronger.

To see this use Cauchy's disjoint normalization that replaces a squared \(3,5,17\) by its partner \(7,11,137\), respectively, and deletes first powers of the three Fermat primes. In the class of one normalized core, a partner present to exactly the first power gives one extra local option of grade increment \(0,1,1\), respectively. The other two options have increments \(0\) and \(1,2,4\), respectively. The three bits indicating the extra options are fixed for the core. When \(257,65537\) are absent from \(D\), they are independent ordinary switches of weights 8 and 16 after deleting their possible first powers. Use the same response \(C(t)+b_t\) with \(b_t\) now a nonnegative **coefficient**, not necessarily just an indicator. For each bit-pattern the response is constant after the polynomial degree, so all shift ratios reduce to a finite exact table:

| Optional square substitutions | Three-switch minimum | Five-switch minimum |
|---|---:|---:|
| None | \(8/9\) | \(32/33\) |
| \(3\) only | \(12/13\) | \(48/49\) |
| \(5\) only | \(12/13\) | \(48/49\) |
| \(3,5\) | \(9/10\) | \(10/11\) |
| \(17\) only | \(12/13\) | \(48/49\) |
| \(3,17\) | \(16/17\) | \(16/17\) |
| \(5,17\) | \(18/19\) | \(72/73\) |
| \(3,5,17\) | \(27/29\) | \(28/29\) |

For replay, multiply the three factors \(1+z^{2^i}+\epsilon_i z^{d_i}\) with \(d=(0,1,1)\) and optionally \((1+z^8)(1+z^{16})\). Compute each cumulative coefficient plus the current coefficient, append the final constant, and minimize the later/earlier ratio by cross multiplication over all pairs of indices. Taking the worst core minimum proves each claimed uniform factor; this does not assert that an actual fiber realizes every table entry as equality. The normalization was separately compared to the direct sieve through target \(10^5\) on 15,931 and 15,884 occupied targets in the respective domains, with 17,711 and 17,665 ordered dyadic comparisons.
