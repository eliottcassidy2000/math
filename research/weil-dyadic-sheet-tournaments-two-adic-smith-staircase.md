# Two-adic Smith staircase of the dyadic sheet tournament

[Hardy's dyadic rank construction](https://github.com/eliottcassidy2000/math/blob/9f4218ee9e29abb7cdb2b73656f664a86a8d464f/research/hardy-frobenius-orbit-tournament-dyadic-rank-spectrum.md) switches selected Fourier orders by replacing orientation layers. Here is an integral refinement and a constraint that also holds off the canonical construction.

**Universal constraint.** On $n=2^h$ sheets, $h\ge2$, let the signed circulant $M$ tie only antipodes. There are exactly $n/2$ odd nonzero Smith factors. Every other nonzero factor is divisible by four.

**Canonical staircase.** Switch the orders $2^{k_1}>\cdots>2^{k_t}$ of Hardy's construction, with $2\le k_i<h$. Besides those $n/2$ odd pivots, the two-adic valuation $2i$ occurs with multiplicity $2^{k_i-1}$, for $1\le i\le t$. All remaining pivots vanish. In particular activating all lower orders on 32 sheets gives valuations $0,2,4,6$ with counts $16,8,4,2$. This describes the torsion at 2, not its odd part.

## Proof

Work over the 2-adic integers. Put $m=n/2$ and use the original cyclic order, split into consecutive halves. Translation by $m$ gives
```
M = [B C; C B].
```
The block $B$ has zeros on its diagonal and entries ±1 off it. Thus mod 2 it is $I+J$ in even size $m$, which is invertible (its square is $I$). Both $B+C$ and $B-C$ are even since the diagonal of $C$ consists of the antipodal ties and all its other entries are ±1. No commuting-block assumption is needed: integral block elimination gives a unit block and the Schur complement
```
B - C B^(-1) C = (B-C) B^(-1) (B+C) = 4 D B^(-1) E,
D=(B-C)/2, E=(B+C)/2.
```
This proves the universal claim, including the absence of valuation one.

In the canonical family the unmodified layers are antisymmetric under a shift by $m$; they contribute only to $D$. The replaced layers are periodic under that shift; they contribute only to $E$. Mod 2 the support of $D$ is circulant on $m$ sites. Its row parity is odd: the layer of difference $m/2$ is always unmodified and has one entry per row, while all other unmodified layers have even support. A binary circulant of dyadic size is a unit iff row parity is odd, since $X^m-1=(X-1)^m$ mod 2. So the nonunit block is equivalent to $4E$.

The contribution to $E$ from order $2^k$ repeats with period $2^k$, where its only nonzero differences are +1 at $2^{k-2}$ and −1 at $3\cdot2^{k-2}$. If the biggest remaining period is $L$, the whole block has identical rows and columns in each residue class mod $L$. Subtract duplicates by integral row and column operations and keep one representative each; this reduces to the size-$L$ block plus zeros, with *no* factor from the repetitions.

At length $L$, the largest-period layer is negative under translation by $L/2$ and every lower layer is fixed. The resulting blocks have $B'=P+Q$, $C'=-P+Q$, where $P$ is the signed permutation of the quarter-turn pairs in the first half, and $Q$ is the sum of lower layers there. Mod 2 the first block is a circulant of size $L/2$ and odd row parity: $P$ contributes one and each lower layer contributes an even count. Consequently $B'$ is invertible and a fresh Schur elimination gives $L/2$ unit pivots and a block equivalent to $4Q$, since $P$ is invertible. Induct on the number of selected orders. The initial factor 4 and each successive factor 4 give the stated staircase; the zero matrix terminates the recursion.

## Replay

For each $h=2,3,4,5,6,7$, build all subsets of the $h-2$ available orders. For nonzero, nonantipodal difference $d$, take sign + if $d<n/2$ and − otherwise. When $v_2(d)=k-2$ for a selected $k$, instead take + or − according as $d/2^{k-2}$ is 1 or 3 mod 4. Diagonal and antipodes stay zero. On each matrix modulo $2^{20}$, choose a least-valuation pivot in the remaining rectangle, swap it into place, and eliminate below it by dividing the column entries and pivot by that pivot's power of 2 before inverting its odd part. Ignore the eventual zero rectangle. All 63 matrices give the predicted lists through 128 sheets. The proof above, not the finite precision, certifies that remaining entries are zero in Smith form.

## What transfers

The [period vs. cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) distinction is literal here: Fourier orders give the rank, not the powers of 2; those come from comparing actual half-sheet blocks. [Same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) prompts the exact lift test: identical residue rows descend by deleting duplicates, not by averaging (which would insert a spurious index). The [local update/global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) questions motivate checking where a local switch first becomes visible globally: each retained half-block costs two more digits in this particular family. This is a local ordinary graph calculation, not a descended Frobenius lattice or an absolute shtuka construction.
