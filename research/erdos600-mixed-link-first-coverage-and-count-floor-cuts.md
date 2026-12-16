# First coverage tightens the mixed-link reuse budget

Continue [Euler’s mixed reuse matrix](https://github.com/eliottcassidy2000/math/blob/3f17827306d7b8271ff6a3c8dfe1ef00782f16b2/research/erdos600-schlafli-mixed-link-pairwise-reuse-matrix.md) in the page-local Schläfli host. Let x count the actual board edges and T the total number of link incidences on those edges, including a named reference when present. Every actual edge belongs to one or two links, not zero. Therefore the exact number of board edges repeated across pairs is **T−x**, not an independent allowance of x. If the ordinary link multiplicities are n_i with type sizes e_i, and the reference has E edges, the necessary constraint is
```
Σ_i n_i Z(ref,i) + Σ_i binom(n_i,2) Z(i,i) + Σ_(i<j) n_i n_j Z(i,j)
   ≤ E + Σ_i n_i e_i − x.
```
Without a named reference omit its two terms. The local row for any selected ordinary type i also pays Z(ref,i) before allocating its e_i slots to other ordinary links. These constraints retain the lower coverage and the upper reuse in the same board, and are valid even if other bounds on the histograms are relaxed separately.

## A hostile aggregate example

On the 15×16 board with x=140, H=100, mix six (9,9,11) links, one (8,9,11) link, and twenty-three (4,4,4) links. These are relaxed counts, not a graph. Euler's matrix gives 2,1,0 for the two large types. The small type has lower overlap zero against itself and against both large types. Every local reuse row passes, including the exact 11-slot row of the first large type, and the old global budget passes with 36≤140. But the incidence sum is only 169 and thus at most 29 actual edges may repeat. The required 36 exceed that budget. This shows a failure detectable by first coverage even after the mixed local test.

## A linear cut without branching whenever a type group has a count floor

On a group G suppose Z(i,j)≥a_i+a_j (also on the diagonal), with nonnegative rational weights a_i. If there are s chosen heads in G, their forced repeat sum is at least
```
                       (s−1) Σ_(i∈G) a_i n_i .
```
Each chosen head's weight is counted once per partner. If an independent upper screen proves a putative competitor must have s≥s₀≥1, the displayed first-coverage inequality now gives an unconditional **linear** cut with s₀−1 in place of s−1. A shortage certificate for s≤s₀−1 suffices; one does not have to guess each head's type. For Euler’s pair, take a_(9,9,11)=1 and a_(8,9,11)=0. The bound is exact for this pair’s reuse matrix, since 2 binom(a,2)+ab=a(a+b−1). Other pairs can remain unpriced independently.

One can also convexify a single conditional row at known upper multiplicity u_i. Write C_i=e_i−Z(ref,i), z=Z(i,i), and let M be an unconditional upper bound for S_i=Σ_(j≠i)Z(i,j)n_j with n_i=0; increase M if needed so M≥C_i+z. The valid chord inequality is
```
u_i S_i + (M−C_i+z(u_i−1)) n_i ≤ u_i M .
```
At zero it uses the unconditional bound, at u_i it is the exact local row, and between those it majorizes C_i−z(n_i−1). A finite coefficient greater than e_i can replace an impossible-pair entry when forming the local row. The unconditional bound M can be computed by a separate shore-budget upper certificate. These are cuts for the remaining balanced size-30 pages, not a claim that those pages are excluded.
