# Sparse terminal spill: an unrestricted all-layer optimum

The [first two-layer gap and depth-four example](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a7b0d8bba1337f7e64964cfb49942b0a3b0c4eb7/sources/scalar-angular-unrestricted-first-two-spill-layers-gap.md) use empty top fibers to constrain lower reciprocal inputs. The same comparison can be iterated down the entire projective tree with explicit quantitative slack.

Use the balanced rank-two **transpose** terminal model of depth b>=3, with odd p, weight 1<=j<=p−2, and a prescribed nonzero first leading word f of Veronese rank ρ (the minimum number of weighted projective linear-form powers). All other leading words vanish. Set c=p−j and S=(b−2)ρ(j−1). Suppose
```text
c > S;                         p(c−1) > cρ+S.
```
Then even allowing **every** reciprocal input layer, the minimum number of actual corrections above depth one (nonzero mod p^b) is
```text
ρ[(b−2)(p−1)+(p−j)] .
```
Moreover every minimizing layer-count profile is ((p−1)ρ,...,(p−1)ρ,(p−j)ρ). In particular at weight two this solves ambient depth four for every odd p>=7, for every prescribed quadratic binary form (ρ=1 or 2). It also covers depth three for all p>=5, and for rank two it applies at any b with 2(b−2)<p−2. For example p=11, j=2, f=XY at depth 6 requires corrections (20,20,20,20,18), total 98, rather than the sum 90 of the separate minima.

## Inputs and the upper witness

In y=Nw, the contribution from reciprocal depth e to output depth d is p^(t−1)F_t, where t=d+e−b>0, otherwise zero. Here F_t is the unweighted angular convolution, with input masses summed down to depth t and the output pulled back. In the alternating Gram chart each depth-(t−1) parent matches one parent; its child convolution modulo p is a polynomial of degree j whose leading coefficient is a unit multiple of the corresponding input mass. The first layer sees only the root masses of w_b. At least ρ roots therefore have unit mass modulo p.

The [known separate-layer bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c9818bde29ef11e9e601f96d346e19dfe90fa4b7/sources/scalar-angular-prescribed-first-digit-each-layer-spill.md) is cρ at every output depth >1. The upper witness follows one reciprocal branch for each of ρ terms of a minimum decomposition, and splits only at its last child fiber. There solve j selected zeros and one mass equation by Vandermonde over Z_p. The top then uses c children per branch and each earlier output depth has just one translated power per root, costing p−1 children. This is the [top-only construction](https://github.com/eliottcassidy2000/math/blob/bfc394b0908f6a07d8f43db9954cb4ad997df29f/research/ramanujan_angular_terminal_top_only_joint_spill_optimum.md), and provides an upper bound also when lower inputs are allowed.

## Empty top fibers start the back-propagation

Consider any lift no more expensive than that witness. Its total budget exceeds the sum of the individual lower bounds by S, so **every** layer costs at most U=cρ+S. The [top support bound per nontrivial sibling fiber](https://github.com/eliottcassidy2000/math/blob/91b64b57be1cbd7812aed4f4ccadaed8b66d6697/research/ramanujan_angular_transpose_terminal_top_spill_exact.md) is c. The condition U<c(ρ+1) therefore allows at most ρ nontrivial top fibers. Each active root requires one such fiber (a unit top parent mass gives a degree-j child polynomial even if all lower contributions are present). Consequently there are exactly ρ active roots, and just one occupied top parent below each of them. Every other top parent has zero w_b mass modulo p. Projected to any intermediate level, the active input masses thus follow a single branch per active root.

At output depth b, remove the w_b term by reducing modulo p^(b−1). In each depth-(b−2) parent there are at least p−1 depth-(b−1) children with empty top blocks. The lower terms from e<=b−2 are constant there, and the term from e=b−1 is p^(b−2)F_(b−1)(w_(b−1)). The equalities at empty children first force that constant to be divisible by p^(b−2); then after division the residual degree-j polynomial vanishes at at least p−1 points. Since j<=p−2 it vanishes identically. Its leading coefficient shows the w_(b−1) masses at depth b−2 are divisible by p.

## Descend one layer at a time

Suppose 3<=d<b and the w_(b−1) masses at depth d−1 are divisible by p. The w_b term at output depth d is divisible by p^(d−1), and so is its next term p^(d−2)F_(d−1)(w_(b−1)). All remaining terms are constant on each depth-(d−2) block, which contains p² physical marks at output depth d. If such a constant were nonzero mod p^(d−1), the whole block would change, impossible since U<p² (use c(ρ+1)>U and ρ<=j+1). So we may divide the entire output by p^(d−1) and read it mod p.

At a depth-(d−2) parent, this divided lower-input contribution is a polynomial of degree at most j in the depth-(d−1) child label. Its degree-j coefficient is the parent sum of the divided w_(b−1) masses. If the polynomial is nonzero, it has at least c nonzero child values. At most one of these children can carry the active w_b branch, because at most one such branch passes through each root. On every other child, all p physical output marks change (the divided top term vanishes). That would cost at least p(c−1)>U, a contradiction. Thus the polynomial vanishes and the w_(b−1) mass at depth d−2 is divisible by p². In particular it is divisible by p, which is the hypothesis for the next shallower step. All lower terms vanish in the divided residue of y_d, leaving one translated power per active root and forcing (p−1)ρ actual marks at this depth.

At d=2, if b>=4 the induction already gives w_(b−1) root masses divisible by p², so in y_2/p mod p the lower term disappears. If b=3 the starting argument only gives divisibility by p. Then the lower term can be a degree-j projective word. If nonzero, it has at least c+1 nonzero roots; at least one is inactive because c>S≥ρ(j−1) when j>=2 (for j=1 the separate-layer bound already equals the construction). That whole inactive fiber costs p marks, in addition to the active minimum cρ. This cannot improve on (p−1)ρ since p>ρ(j−1). If the lower word is zero, the single branch again gives (p−1)ρ. This completes both the minimum and the equality profile.

The exact specific case p=5,j=2,ρ=2,b=4 lies just outside c>S and is settled by the [separate first-two-layer argument](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a7b0d8bba1337f7e64964cfb49942b0a3b0c4eb7/sources/scalar-angular-unrestricted-first-two-spill-layers-gap.md). The present induction gives a uniform regime at arbitrary depth; it does not settle fixed small p and growing b, or a projective Lean lift.
