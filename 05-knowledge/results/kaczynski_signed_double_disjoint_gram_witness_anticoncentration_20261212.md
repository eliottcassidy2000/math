# Disjoint four-site Gram witnesses force deck anti-concentration

2026-12-12. This amplifies [Shannon's one-witness fixed-weight bound](shannon_signed_double_four_site_gram_blind_bases_20261212.md).

Let \(B\) be the skew adjacency of a tournament, \(G=BB^{\mathsf T}\),
and suppose there are \(m\ge1\) pairwise site-disjoint quadruples
\((i,j,u,v)\) with
\(G_{iu}-G_{ju}-G_{iv}+G_{jv}\ne0\).
Choose the internal signs of the signed double with a uniform
\(k\)-set of plus signs, where \(\epsilon n\le k\le(1-\epsilon)n\)
for fixed \(\epsilon>0\). No five-deck or six-deck atom then has
probability larger than \(C_\epsilon m^{-1/8}\). The same holds
for a cut-of-\(G\) atom. This needs no conditions on the sizes,
signs or dependencies of the other Gram entries.

## 1. Isolate independent pairs inside the fixed-weight slice

In each witness pair the sites as \((i,j)\), \((u,v)\).
A block is active if precisely one site in each pair is selected.
The activation probability is
\(4(k)_2(n-k)_2/(n)_4\), bounded below by a positive constant
depending on \(\epsilon\). For two different blocks the joint
probability is \(16(k)_4(n-k)_4/(n)_8\), so their covariance
is \(O_\epsilon(1/n)\) by the fixed-degree falling factorial formulas.
There are at most \(n/4\) blocks, hence the number of active
ones is \(\Omega_\epsilon(m)\) except on probability
\(O_\epsilon(1/m)\), by Chebyshev.

Condition on the site choices outside the active blocks and on
the two one-of-two conditions within each active block. The
remaining two switches in every active block are independent
fair bits, across all the blocks. In these bits \(X_i,Y_i\)
the cut is a quadratic polynomial of the form
\[
 Q(X,Y)=Q_1(X)+Q_2(Y)+X^{\mathsf T}M Y,
\]
and every \(M_{ii}\) is minus twice the corresponding nonzero
four-site contrast. Indeed an edge contributes
\(G_{pq}(z_p+z_q-2z_pz_q)\), and the two sites of a pair now
have bits \(X,1-X\) or \(Y,1-Y\).

## 2. An elementary quadratic bound from a matched diagonal

With \(d\) independent bits on each side, suppose the diagonal
of the real \(d\)-by-\(d\) matrix \(M\) is nonzero.
For independent \(X,X',Y\), let \(\alpha=\Pr(Q(X,Y)=a)\).
Cauchy--Schwarz conditional on \(Y\) gives
\[
 \alpha^2\le\Pr(Q(X,Y)=Q(X',Y)).
\]
Given \(X,X'\), this is one linear equation in the \(Y\)'s with
coefficients \(M^{\mathsf T}(X-X')\). A linear combination of
\(q\) fair independent bits with nonzero real coefficients has
every atom \(O(q^{-1/2})\): flip the bits of negative coefficient
and use the middle-layer bound for an antichain of subsets,
which follows by counting random inclusion chains.

It remains to show that the random coefficient vector has at
least \(c\sqrt d\) nonzero entries, outside probability
\(O(d^{-1/4})\). Call a row of \(N=M^{\mathsf T}\) dense if it
has at least \(\sqrt d\) nonzero entries. If half the rows are
dense, condition on \(X'\) and apply the linear bound to each
dense row. The expected number of dense rows that vanish is
\(O(d^{3/4})\); Markov gives the claim in this case.

Otherwise at least \(d/2\) rows are sparse. On their index set
join distinct \(i,j\) if \(N_{ij}\) or \(N_{ji}\) is nonzero.
The graph has average degree \(O(\sqrt d)\), so an independent
set of size \(\Omega(\sqrt d)\) exists: a random order selects
each vertex that precedes all its neighbors with probability
\(1/(1+\deg v)\), and those selected vertices are independent.
The submatrix on this set is diagonal with nonzero diagonal.
Condition on \(X'\) and on the \(X\)'s outside the set.
Each retained row is nonzero with probability at least one
half, independently of the other retained rows. Chebyshev
already bounds the chance of losing a fixed fraction of these
rows by \(O(d^{-1/2})\). This proves the claimed retained count.

The conditioned linear atom is therefore \(O(d^{-1/4})\),
including the bad event. Taking a square root yields
\(\alpha=O(d^{-1/8})\), and part 1 proves the slice bound.
Shannon's cut ledger says each full deck atom fixes its Gram
cut value; that supplies the asserted deck bound.

## 3. A structural inverse consequence

If some deck has probability at least \(\delta>0\) on the
central slice, any disjoint family of nonzero contrasts has
size \(O_\epsilon(\delta^{-8})\). A maximal family therefore
uses at most \(O_\epsilon(\delta^{-8})\) sites and meets every
nonzero contrast. After deleting those sites from the index
set, the off-diagonal entries in the remaining **principal
submatrix of the original Gram matrix** have the additive
form \(a_i+a_j\), by the four-site cocycle. This is not a
claim about recomputing the tournament Gram matrix after
deletion.
