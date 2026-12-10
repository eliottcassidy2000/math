# A named unimodular cube basis for every disjoint-swap Smith slot

The [all-arity swap index theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796874997267709) gives the exact number of carries at each dyadic level. The same complement argument produces a simple *named basis*, using only coordinate differences and anchored wedges. It also identifies a minimum set of ordinary marked wedges that repairs all the carries at once.

Let \(D_r\subset\Lambda^rK\) be the disjoint \(r\)-swap lattice on \(n\ge2r\) vertices, with \(K\) the root lattice. Use the anchored basis \(f_i=e_i-e_n\), \(1\le i\le N=n-1\). On the subsets of \([N]\), choose the standard symmetric chain decomposition by bracket matching: read zeros and ones left to right, pairing a one to the last available earlier zero. In a chain, the paired ones form its minimum \(A\), their distinct paired zeros are the lower partners \(p(i)<i\), and the level-\(r\) set \(R\) is obtained by adding some of the unpaired labels \(F=R\setminus A\). The number of chains crossing both rank \(r\) and rank \(s\le\min(r,N-r)\) is \(\binom Ns\). This is the same [symmetric-chain indexing used for inclusion bases](https://arxiv.org/abs/0709.3144).

For every \(r\)-set \(R\), let \(k=|A|\) on its chain and define
\[
 w_R=\ \pm\!\left(\bigwedge_{i\in A}(f_i-f_{p(i)})\right)
                \wedge \left(\bigwedge_{j\in F}f_j\right),
\]
with the sign chosen so that the coefficient at the increasing basis wedge \(f_R\) is \(+1\). Every other term replaces one or more elements with a distinct smaller partner, so its sorted \(r\)-set precedes \(R\) lexicographically. Consequently the \(w_R\) are a unimodular integral basis. The exact Smith basis statement is
\[
 \boxed{\quad D_r
   =\bigoplus_{R\in\binom{[N]}r}
                2^{\lfloor (r-k(R))/2\rfloor}\,\mathbb Z\, w_R.\quad}
\]

## Why the divisibility of each named cube is exact

Write \(t=r-k\) for the number of filler vertices. Remove the \(2k\) named swap endpoints: the complement contains the anchor, the entire filler, and at least \(n-2k\ge2t\) vertices. When \(t>0\), apply the [disjoint-swap exponent theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796874892859029) at arity \(t\) on this complement. It writes \(2^{\lfloor t/2\rfloor}f_F\) as an integral sum of disjoint \(t\)-swaps. Wedge back the \(k\) named factors. The result is in \(D_r\); \(t=0\) is one matching without this step. Therefore the displayed diagonal lattice is contained in \(D_r\).

Its number of diagonal powers at least \(2^j\) is exactly the number of level-\(r\) chains whose minimum has size at most \(r-2j\). As \(r-2j\le N-r\) for \(j\ge1\), every chain crossing rank \(r-2j\) crosses rank \(r\), so this number is \(\binom N{r-2j}\). These are the exact lower indices supplied by the divided contractions, or directly by the [all-arity layer theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796874997267709). Thus the containment has index one. In particular each *specific* \(w_R\) has order exactly the displayed power, not merely a generic bound or a multiplicity count over all modes.

A practical coordinate decoder is therefore: expand into anchored exterior coordinates, use lexicographic unit-triangular back substitution to read the coefficient of each \(w_R\), and reduce it modulo its own \(2^{\lfloor(r-k(R))/2\rfloor}\).

## Optimal named repair by ordinary anchored wedges

Mark just the \(r\)-sets \(R\) whose chains start at rank \(k\le r-2\), but use the ordinary wedge \(f_R\) as the extra probe, not a signed cube. There are exactly \(\binom N{r-2}\) such marks. The unit-triangular expansion of \(f_R\) in the cube basis has its leading term \(w_R\); all other terms have earlier \(r\)-sets. Modulo \(D_r+2\Lambda^rK\) the unmarked cube modes are zero (their Smith factor is 1). Restricting the triangular matrix to the marked set therefore still gives a basis of the mod-2 quotient. Since the integral quotient is a finite 2-group, generating it mod 2 generates it integrally: successively correct the residue mod 2, divide the remaining error by 2 in the quotient, and iterate. Fewer than \(\binom N{r-2}\) added scalar wedge probes cannot generate that mod-2 quotient.

Thus the parity and higher-power constraints can be repaired without a random search for marks or a choice of symplectic normal form. The named low-start chains specify exactly which ordinary wedge observations to keep.
