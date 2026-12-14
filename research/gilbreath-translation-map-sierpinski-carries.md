# Gilbreath by translation: signed Sierpiński sources and a shortest-path certificate

## Scope

Write \(a_j=(p_{j+3}-p_{j+2})/2-1\), with the primes numbered from 1 and \(j\ge0\).
Let \(D(a)_j=|a_j-a_{j+1}|\) and \(H_{s,j}=D^sa_j\). Gilbreath is equivalent to
\(H_{n,0}\le1\) for all \(n\ge0\): the first half-gap is 1, shifting the tail
by 1 does not change its difference rows, and on the original odd wall
\(|1-2h|=1\) exactly for \(h=0,1\). See
[Chase–Hunter–Tao](https://arxiv.org/html/2607.08712v1) and
[the sieved-model proof](https://arxiv.org/html/2612.17568v1).

## 1. The exact extra information, on a fractal carrier

Let \(S\) be the shift, \(L=1-S\), and \(c_{s,j}=(H_{s,j+1}-H_{s,j})_+\).
Then \(H_{s+1}=LH_s+2c_s\), hence
\[
 H_{n,0}=(L^n a)_0+
     2\sum_{s=0}^{n-1}\sum_{j=0}^{n-1-s}
     (-1)^j\binom{n-1-s}{j}c_{s,j}.
\]
Modulo 4 a source contributes exactly where \(j\) is digitwise contained
in \(n-1-s\) in binary. The nonzero source is the direction of comparison
of the same two parents, but only if their parities differ. At \(n=2^r\)
there are exactly \(3^r\) eligible source positions; this does not assert that
all the positions have a nonzero value or that they can be computed directly
without the integer triangle. The earlier [mod-four source
chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-mod-four-tournament-source-pascal.md)
and [two-chart Frobenius
test](rule90_absolute_fold_gluing_and_chan_pak_dyadic_read_20261214.md)
provide the 4-adic starting point.

For modulus \(2^k\), retain exactly the terms with binomial valuation
\(<k-1\), using each source only at its required precision. The coefficient
support is counted exactly by the sum of coefficients of degree \(<k-1\) in
\[
   [1,0]\begin{pmatrix}3&z\\1&3z\end{pmatrix}^{r}[1,0]^{\mathsf T}.
\]
Indeed Kummer's carry criterion counts borrows in \(j\) subtracted from
\(m=n-1-s\); scan low to high, marking each outgoing borrow by \(z\).
Both boundary borrow states are zero. Thus mod 8 requires
\(3^r+(r-1)3^{r-2}\) eligible sources for \(r\ge2\). For \(k\) fixed the
bound is \(O_k(3^r r^{k-2})\): for \(\ell\) borrows choose their positions
and bound the product of the multiplicities by \(3^r\). For a squared-log
gap cap one can take \(k=O(\log r)\) and still have
\(3^r\exp(O((\log r)^2))\) rather than order \(4^r\) reads for one dyadic
apex, **if the necessary source digits can be supplied**.

Quadratic reciprocity yields an actual separable overlay. Let
\(x_j=(p_{j+2}-1)/2\bmod2\). For distinct odd primes the reciprocity
correction exponent on the pair \((i,j)\) is \(x_i x_j\).
Extend this *correction mask* to the diagonal by the same expression
(the Legendre symbol on the diagonal is not a sign).
Applying XOR differences in each of the two axes produces
\(((1+S)^u x)_i((1+S)^v x)_j\). The first diagonal difference of the
prime-phase sequence supplies gap parity up to the known constant 1
from normalization. Thereafter the constant dies. At dyadic depths
each output along an axis reads only the two endpoints. This gives a
literal product of Pascal probes, not an assertion that the Legendre
matrix recovers gap height. Over \(\mathbb F_2\) plus and minus coincide;
over the integers the absolute value chooses one of two signs, and that
choice is the carry source.

## 2. Where to read more digits: charge the sibling

In the ancestor triangle of \((n,0)\), trace a path downward in row
number to one input \(a_j\). Each move chooses a parent and pays the
value of the other parent, the sibling. For any path \(\gamma\) write
\(W(\gamma)=a_j-\sum_{v\text{ sibling on }\gamma}H(v)\). Then
\[
 H_{n,0}=\max_\gamma W(\gamma).
\]
This is max-plus dynamic programming: \(|x-y|=\max(x-y,y-x)\).
The always-larger-parent path attains equality; all other paths give
lower bounds. For *lower* tolls \(0\le l(v)\le H(v)\), taking the maximum
instead gives an *upper* bound on \(H_{n,0}\). In particular read
\(l(v)=H(v)\bmod 2^k\) as the least nonnegative residue. On a path,
the parity toll is exactly the number of times its observed
cell parity changes, since child parity equals chosen-parent parity XOR
sibling parity.

This pairs the sparse carry computation with an adaptive stopping
criterion. Start with parity. If a candidate path still has budget at least
2, read more digits on its siblings, or on a cut shared by several such
paths. If the true apex is binary, every unresolved path must still have
at least one undercharged sibling, because even the real cost gives
\(W(\gamma)\le1\). In a finite cone this procedure terminates if unresolved
siblings are raised all the way to their exact height as needed. The
proof question is no longer to compute every cell; it is to bound the
precision and locations of the repairs uniformly in the rank.

[Replay](../04-computation/experiments/gilbreath-translation-replay.js):
392 residue identities, and the first 1,024 prime apexes. Parity tolls
certify only 57 of those 1,024. In a separate 2,048-apex run, mod
2,4,8,16 tolls certify 57, 141, 1,510, 2,048 respectively; first
uncertified depths are 57, 108, 814, none. The maximum input is 21 and
12 inputs reach 16, so the last check did not simply retain the exact
value everywhere. All statements here concern the specified finite
prefix. The fixed-modulus and growing-modulus obstruction questions
are separate.

Parity and a bounded gap size alone cannot prove the result on general
tapes. Compare the zero tape with \(a_0=0\) and \(a_j=2\) precisely at
\(j=1,2,4,\dots\). Both are parity-identical. On the second tape \(D\)
is \(2\) times binary XOR after dividing by 2. At depth \(2^r\)
its apex is therefore 2. Both lift to increasing odd integer tapes
by using gaps \(2(a_j+1)\); this is not a counterfeit with actual primes.

## 3. The hypothesis map

These are sufficient statements or paired packages, not claims of
implications from famous conjectures with similar-looking conclusions.

1. **Cramér + inverse-obstruction exclusion.** Use the exact scales of
   Chase–Hunter–Tao Theorem 1.6: gap cap \(2^M\), no long zero interval,
   and no long shallow \(\{0,d\}\) interval at the prescribed scales, in
   each large anchored cone. Cramér supplies the cap, not the two
   exclusions. Include an effective start covered by a finite check.
2. **A periodic scar.** Assume every sufficiently late surviving cone
   forces exact \(P\)-periodicity in the mod-2 half-gap tape across one
   fixed logarithmic rank band \([N^u,N^v]\), with \(P\le N^{v-\delta}\).
   The repo's [actual prime mismatch theorem](gilbreath_mismatch_in_every_fixed_log_rank_band_20261214.md)
   vetoes this. The missing direction is from a bad cone to a scar at
   the stated rank scale, not another nonperiodicity test.
3. **Ordered Brown completeness + mass.** For the preceding prefix
   let \(w=(w_0,\ldots,w_{I-1})\) be the right antidiagonal issued from
   its last input, from top to bottom. The next gap is folded in this
   order by \(x\mapsto|x-w_i|\). If \(w_i\le1+\sum_{j>i}w_j\) at every
   step, Muney's complete-fold criterion says the full accepted
   interval is \([0,1+\sum_i w_i]\). A lower bound on the mass that
   dominates the next gap suffices with completeness (e.g. mass
   \(\gg n/\log n\) plus Cramér). Neither condition alone supplies the
   other. A weaker target: a proved hole-free initial interval through
   the Cramér cap, rather than full completeness.
4. **One physical separator per prefix.** If at some earlier layer all
   ancestors of the target wall cell lie in \(\{0,1\}\) in the
   normalized array, XOR stays binary to the target. A disjoint
   triangular cover can certify this only if it actually gives such
   separators or certified tolls, not from its area or its projection.
   The [cap-four two-wheel proof](gilbreath-cap-four-two-prime-local-proof.md)
   is a local model of how to certify cells; a growing-cap version must
   handle the initial primes on the anchored cone separately.
5. **Carry-and-cut drainage.** Every backward path from a large apex
   accumulates its starting height minus one in certified sibling tolls.
   It suffices to prove this for paths surviving a cheap residue cut,
   and to evaluate extra digits only on those paths. Hypotheses purely
   about parity drainage at every order are already excluded by the
   finite replay. A growing or adaptive precision statement, with a
   prime-specific lower bound on the nonparity tolls, is a distinct
   target.
6. **A quantitative sieve-to-tower transfer.** A growing-order
   consecutive-prime distribution theorem strong enough to give an
   *effective integer-zero count* of bad anchored cones on dyadic
   rank blocks would import the Granville-model method. A total bad
   count \(<1\) in each block suffices. Fixed-order Hardy–Littlewood,
   bounded gaps infinitely often, and almost-sure results in a random
   model are not such estimates. Proving a summable probability for a
   random surrogate does not prove a bound for the designated tape.
7. **Counterexample descent.** If any bad anchored apex above a known
   depth forces a smaller bad anchored apex, choose the first bad one
   and contradict finite verification. Merely finding a bad apex in
   a shifted window is insufficient: some such prime windows already
   occur, including the five-term example in the cap-four note.
8. **Real reconstruction with an integer margin.** A certified approximate
   upper bound below 2 suffices for integer apexes. The general error
   bound through a depth-\(n\) triangle is
   \(\sum_j\binom nj|\Delta a_j|\), by induction and the reverse triangle
   inequality. With only the incoming endpoint uncertain, the exact
   Lipschitz constant is 1 (composition of real folds). Thus rational or
   real endpoint approximations are viable with an explicit margin,
   but replacing the entire integer cone by a real average is not.
9. **Analytic finite tail.** If the power series with nonnegative
   integer coefficients \(\max(0,H_{n,0}-1)\) has bounded radial
   limit at 1, defects have finite total mass. A radius of convergence
   \(>1\) is stronger and also suffices for eventual truth. A computable
   tail bound and a check of the remaining finite prefix are needed for
   the original conjecture. This repackages the remaining burden rather
   than obtaining it from the location of zeta zeros.
10. **Finite-state certification.** A sound, complete-for-the-prime-input
    recursive boundary language together with all-state certified
    contraction would finish the proof by induction on gluing. A bare
    finite register for the unsigned cell cannot do this at higher
    precision; see the two-chart quotient result. The useful object is
    a marked boundary register with shared orders, not a separate
    existential completion for each side.
11. **A covering-system translation.** Cover every admissible
    finite-state bad address by a genuine contradiction channel, like a
    named divisor in the Selfridge cover. This is sufficient only after
    proving all large actual *anchored* bad cones fall in that state
    language and the cover works on every level. Average coverage,
    finite local vetoes or the bare period of the drawing are not a cover.

RH/GRH, abc, fixed-order Hardy–Littlewood, Fermat-prime finiteness,
the least Sierpiński number conjecture, Collatz and Chan–Pak are not
asserted here to imply Gilbreath. The bridge here is an explicit missing
statement for each usable proof style, not an independence claim.

## 4. Prior-work branches

- [March Sierpiński tournament hierarchy](../04-computation/sierpinski_tournament.py)
  and [the output](../05-knowledge/results/sierpinski_tournament.out):
  recursive support growing as three copies per dyadic level. The
  exact shared invariant in this note is the Pascal support count, not
  an identification of tournaments and primes.
- [June Pollock carry pair](../07-reflections/pollock-sierpinski-carry-and-defect-pairs.md)
  and [its hypothesis ledger](../05-knowledge/hypotheses/HYP-2497-pollock-sierpinski-carry-scout.md):
  two aligned endpoints see what scalar residues miss. Here the
  same-principle pair is sibling height and the direction of its
  comparison, in one physical triangle.
- [The September absolute-difference experiment](../04-computation/experiments/gilbreath_20260926_ca.py)
  and [universal edge traces](../05-knowledge/results/forest_20260926_gilbreath.md)
  link backward to [Collatz ordered carry excursions](../05-knowledge/results/forest_20260926_excursions.md),
  sideways to [Bernoulli boundary jumps](../05-knowledge/results/forest_20260926_bernoulli.md),
  and forward to [signed circuit budgets](../05-knowledge/results/nextforest_20260926_circuit.md).
  A Pascal edge trace is reversible for binary input, not for integer
  height. One-sided binomial erosion heuristics need a real toll bound.
- [Sessions 39](../05-knowledge/results/session39_signed_phases_and_prime_cylinders_20261023/SYNTHESIS.md),
  [40](../05-knowledge/results/session40_marked_ports_square_sum_20261023/SYNTHESIS.md)
  and [41](../05-knowledge/results/session41_owned_attachments_fibonacci_20261023/SYNTHESIS.md)
  are consecutive. Their niche ideas are signed prime cylinders and
  \(\mathbb F_3\) transport, one shared incidence bit for marked ports,
  and the zero-size Zeckendorf slot retaining a compatibility condition.
  They motivate fixed labels and common side conditions when merging
  the two parent comparisons, not an unproved arithmetic reduction.
- [Selfridge 78,557 versus the width-36 Rule 90 clock](sierpinski_78557_rule90_width36_clock_20261213.md)
  and [signed/smooth-order cover obstructions](hardy_sierpinski_joint_period_support_obstruction_20261213.md):
  the named divisor certificate has period 36 while the Rule 90 impulse
  at width 36 has eventual period 28; the exact added independent clock
  has nine states. It is an example of keeping precisely the arithmetic
  address needed for a graph-coverage argument.
