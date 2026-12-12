# Two exact exterior lengths split Darby triangles, but no finite coarsening does

**PROVED on Darby's actual Γ₁ host.** The pair of exact outer endpoint-run lengths is a countable edge palette with no monochromatic triangle. Yet every finite function of those same two lengths has a monochromatic triangle, even after any symmetric edge erasure whose neighborhood order types have a fixed uniform bound below Ω=ω^(ω³). This tests two of the six exact exterior lengths, not an arbitrary function of all six or of numeric labels. Erdős #592 remains open.

This extends the [finite-group and bounded-rank shift obstruction](erdos592_darby_fractional_palette_vc_and_atom_obstruction_erdos_20261212.md) in one new direction: the two retained lengths are literal unbounded integers, not residues. The proof uses a different recurrence rather than requiring two edges to have the very same pair of lengths.

## 1. Exact endpoint lengths are sufficient for a countable split

In [Darby's Definition 3.5](https://doi.org/10.1006/jctb.1999.1903), an edge of Γ₁ projects to nine alternating runs; the outer vertex x supplies the first and last, while the four runs of the inner vertex y must each contain a box. The three interior runs of x contain no box. Write P(x,y) and S(x,y) for the lengths of the first and last x runs. These are two of the six exterior lengths; no numeric label enters the read.

In a triangle let x<y<z in first-coordinate order. These roles are nested because the outer vertex supplies both endpoints of each projected merge. Suppose (P,S)(x,y)=(P,S)(x,z). Then y and z start in the same gap of x and end in the same gap of x, since equality of S fixes the last gap in the fixed x word. The second y run relative to x is strictly between those x gaps, so lies between the first and last z labels. It contains a box of y, forbidden because it is now an interior part of y relative to z. Therefore the two edges with outer endpoint x receive different reads. In fact one *different* single read also suffices for a countable split: the number of x labels preceding the second inner run. If the second inner runs for y and z have the same gap in x, that gap lies strictly between the first and last z runs, and the same box contradiction applies.

## 2. Diagonal recurrence for any finite coarsening

Let f(P,S) take r finite colors on pairs of positive integers. Call c persistent if infinitely many rows X have infinitely many entries f(X,R)=c. Beyond some row threshold, any color occurring infinitely often in a row is persistent: each nonpersistent color has only finitely many exceptional rows with that property.

Take r+1 consecutive rows X_0+i past that threshold, allowing X_0 as large as needed. For each integer T compare the r+1 entries f(X_0+i,T+i). Two agree. Some fixed indices i<j and color c agree for infinitely many T. Set X=X_0+i and k=j−i. Then

    f(X,R)=f(X+k,R+k)=c

for unboundedly many R, and c is persistent. Thus one may commit to X and k first, choose a row Z with color c occurring infinitely often *above any later threshold*, and then choose W from that row's c entries *above any further threshold*. Finally R can still be chosen arbitrarily far out from its infinite diagonal set. This order of choices is the point; no uniform bounds on the thresholds are assumed.

## 3. Implementing the recurrence in the actual host

Use [the seven-C-batch actual lift](../../research/erdos592-darby-interior-palette-ordinal-lift.md), with p=1, q=0, and k as above. In notation A₀, B₀, B₁ for the initial a batch and the two opening b batches, and B₂, B₃, A_R for the final b batches and final a batch, its exterior endpoint reads are

    ab: (|A₀|, |A_R|)
    ac: (|A₀|+k, |A_R|+k)
    bc: (|B₀|+|B₁|, |B₂|+|B₃|).

All C batches disappear from the ab projection; all B labels disappear from ac; all A labels disappear from bc. The three read equalities above follow just from merging the two adjacent exterior portions. For reference the merged schedule is

    A₀ B₀ a_k B₁
    C₁ b₁ C₂ b_triangle C₃ b₁ C₄
    a₁ C₅ a_triangle C₆ a₁ C₇
    B₂ a_k B₃ A_R.

In this schematic, lower-case a₁,b₁ mean one ordinary letter, not the upper-case opening batches. All uppercase blocks have the padding and mark conventions of the actual ordinal lift.

* **Choose X and k.** Fix a's top selector large, finish its first full ω² block, and open the active second block. The length of A₀ can be any sufficiently large integer by varying the first ω-countdown selector h before the prescribed itinerary. The number of ordinary preparatory steps is h−(k+p+1); everything before choosing h is fixed, and larger h lets us allocate one more preparatory step per unit. For 1≤k≤r use the maximum of the finitely many lower bounds on X_0 in section 2. This fixes A₀ of length X.
* **Choose Z and the finite scaffold.** After A₀, start b and finish its first block in B₀, then place a_k and finish b's second block in B₁. The same variable-countdown preparation in b's third, active block makes |B₀|+|B₁| range over all sufficiently large integers. Choose Z among persistent rows. Complete the finite seven-C scaffold through the final C batch, finish b's active block in B₂, and place the last a_k. This fixes c and the two outer prefixes, leaving spare whole ω² blocks on both a and b.
* **Choose b and then a.** Vary b's final batch B₃ so that W=|B₂|+|B₃| is in the unbounded c-colored part of row Z. After b is finished, complete a's active block in A_R, then vary a's remaining whole blocks so that R=|A_R| is in the unbounded diagonal set of section 2. The interior itineraries and all required boxes are unchanged. The three colors are respectively f(X,R), f(X+k,R+k), and f(Z,W), all c.

Here the use of exact lengths is compatible with rank avoidance. For a fixed prefix with at least one full ω² block left, imposing that the total length belong to *any unbounded set* of integers leaves the full order type of the suffix family. Partition the suffix completions into convex cylinders by the prefix immediately before the selector of the **last ω block**. In each cylinder the accumulated length is fixed, and the final ω selector h gives the remaining length h+1 (one selector and h countdown steps). The prescribed unbounded length set leaves cofinally many h. Each h-fiber has type ω^h, hence the whole cylinder still has type ω^ω. The lexicographic sum of these cylinder types is unchanged. A lower bound requiring all tail labels to exceed a frozen finite clock also leaves the order type unchanged by the same successor/limit recursion.

For the erasure assertion let each erased neighborhood have order type <ω^δ, δ<ω³, and choose a and b top selectors leaving at least m spare ω² blocks with ω²·m≥δ. During step 3 the allowable b family still has type at least ω^δ, so choose b outside the erased neighborhood of c. After fixing b, the allowable a family likewise still has type at least ω^δ, so choose a outside the two erased neighborhoods of b and c. This uses finite closure of the smaller-order ideal, and retains the three exact palette colors (not necessarily predetermined length values). There is no such claim if one freezes both final lengths before choosing the ordinal tails.

## 4. Random coarsenings also need a nonatomic part

For a random palette based only on these two lengths, assume almost-sure triangle avoidance and a uniform marginal ε on all retained edges. Fix any finite list of observable palettes with positive mass and use their joint membership vector as one finite coloring of the exact pair (P,S). The theorem gives a retained triangle with identical vector on its three edges. That vector is all zero, since no listed palette can contain the whole triangle. Each other palette contains at most two of its three edges, so 3ε≤2 times the probability outside the listed palettes. Exhausting the point masses of the observable law gives nonatomic mass at least 3ε/2. Also, any such palette with finite VC dimension of acceptance events would round by the ε-net argument in the [preceding link result](erdos592_darby_fractional_palette_vc_and_atom_obstruction_erdos_20261212.md), and finite rounding is impossible by this theorem. The 3ε/2 bound is not asserted sharp or compared with the stronger 4ε bound on the different interior-only observation model.

## Remaining target

Any finite triangle-free edge coloring of the full Darby witness would give a negative result at the first unresolved ordinal by successive thinning, but the countable coloring above does not. It also does not prove that an arbitrary finite function of all nine run lengths must fail. The four inner-run lengths, the other exact flank counts, and the actual numeric labels remain possible extra information.
