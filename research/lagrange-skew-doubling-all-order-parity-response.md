# First visibility and exact all-order parity response for skew doubling

This extends the [mixed cubic computation](https://github.com/eliottcassidy2000/each-problem/commit/81f1ec61f01a0cca8a6b19b2237e79e77a18a1a4) and [two-state seam](https://github.com/eliottcassidy2000/math/commit/e8648f9e8b7d1f2e6d26e46a49ffe0006790ca60). The comparison is with the otherwise identical model in which the paired-coset parity constraint is erased; the central component is unchanged.

Write l=2h+1=ord(d). For one paired coset let X_i be its fair signs conditional on product +1, U=sum X_i/2 and V=sum X_i X_(i+1)/2 (cyclic). Before conditioning put x=tanh(s/2), y=tanh(t/2). Define
```
N_l(m,r) = (l/r) binom(m-1,r-1) binom(l-m-1,r-1),
0<m<l and 1<=r<=min(m,l-m).
P_l = 1+y^l + sum N_l(m,r) x^(2r) y^m.
R_l = x^l(1+y^l) + sum N_l(m,r) x^(l-2r) y^m.
```
The unrestricted and parity-plus MGFs are the same hyperbolic-cosine prefactor times P_l and P_l+R_l, respectively. Parity-minus replaces +R_l with -R_l.

Proof: expand each exponential into its cosh factor times (1+x X_i) for a vertex or (1+y X_iX_(i+1)) for an edge. For a selected edge set E the unrestricted average forces the marked vertex set to be its odd boundary; inserting the full product instead forces the complementary boundary. A proper nonempty edge set with r cyclic runs has 2r odd boundary sites. Order the r positive run lengths and r positive gap lengths, pick a marked first run on the named circle, then divide by r. This gives N_l exactly, including periodic words (each labeled set has r choices of starting run regardless of its rotation stabilizer).

The minimum degree of a parity term is h+1, uniquely attained by (m,r)=(h,h): since r<=m and r<=h, l-2r+m>=l-r>=h+1. Its monomial is l*x*y^h. Thus for b=(n/l-1)/2 paired cosets the parity-erased and actual models agree through total degree h. At degree h+1 they differ only on E[U_total V_total^h], by b*l*h!/2^(h+1). This also gives the exact mixed cumulant gap at that degree. If b=0 there is no gap. This is not a comparison between orders with different central components.

There is a closed all-order formula for the entire one-U cumulant column. For the full model (including the central component), let K and K0 be logarithms of the actual and parity-erased MGFs. Then
```
d/ds (K-K0)(0,t) = (b*l/2) y^h(1+y)/(1+y^l).
```
Indeed R_l(0,y)=0, P_l(0,y)=1+y^l, and an x-linear term requires r=h, leaving only m=h or h+1, with N_l=l in both cases. In particular the marginal V law never sees parity; the U marginal first sees it at l. The mixed read moves the parity threshold from l down to (l+1)/2, with no new transfer states. At l=5 the cubic gap is 5b/4, exactly the paired-coset term. The central path can still contribute separately to the uncorrected moment.

Exhaustive replay: 699,048 labeled edge subsets across odd l=3,...,19; count r as the number of 0-to-1 transitions in the circular edge-mask. Empty and full each count once. For each other (m,r), compare to l/r times the two composition binomials above.

Archive connections: [corrected Paley residue chart](https://github.com/eliottcassidy2000/math/commit/6de2886923304c550f9da612ae34d883b1d1b5aa) keeps the physical residue representative before projecting; [Jacobsthal path/cycle distinction](https://github.com/eliottcassidy2000/math/commit/b84afeba39c2e1176522ec348463ce1393e2ee13) likewise changes the closing term without adding local states; [Pascal counter boundary](https://github.com/eliottcassidy2000/math/commit/e13c4223c944e5a7c8c9e542522393d0ea2d20d9) separates a two-way local split from what its terminal measure can distinguish. The peer's [primitive-necklace subtraction](https://github.com/eliottcassidy2000/each-problem/commit/6ad47e1c808b50a0606029cfd73a1d62682ad6b8) is a contrast: there the parity effect is from repetitions, here the first parity-sensitive cover works on each named odd cycle, even prime-length.

Publication scope: saved owner task says “Develop and publish extensions only in Eliott’s existing research corpus and Slack threads”; it also names math/main as the existing notes destination. This is a stand-alone extension of public tournament research from the active same-thread discussion; it does not disclose or use the unrelated manuscript audit, which remains blocked.
