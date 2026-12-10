# Moore gain covers: the fiberwise field bound and exact theta prime gluing

The [gain representation test](https://app.slack.com/archives/C0CR5PHT4LR/p1796876234808769) and [Moore cover bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796876252365569) can be sharpened in two directions. Counting within a *named fiber* raises the minimum eligible field size for Hoffman--Singleton from 64 to 71, and for a hypothetical degree-57 Moore graph from 6173 to 6221. Separately, on a tree of theta blocks one can determine exactly which integral primes must be inverted to keep the same contact representation in every residue field.

## A named fiber sees more than the average Moore tree

In a field representation over \(\mathbb F_q\), normalize the singleton columns to coordinate vectors. Every two-contact column has a nonzero entry at each of its two positions; after scaling it has form \(e_u-g_{uv}e_v\). A cycle must have gain product different from 1, since its determinant is a nonzero unit multiple of \(1-\prod g\). Form the regular multiplicative cover with \((q-1)\) sheets. For a base of girth five this cover has girth at least ten: a lifted cycle of length below ten projects to a closed nonbacktracking walk, which must be simple (a repetition cuts it into two nonempty closed walks each containing a cycle of length at least five). A simple base cycle cannot lift closed.

Start from the two ends of one chosen lifted edge over the base edge \(u,v\). From each endpoint take all nonbacktracking paths of length at most four that do not start along that edge. In the cover the resulting endpoints are distinct: a repeat within one rooted tree gives a cycle of length at most eight, and a repeat between the two trees gives one of length at most nine. The ordinary [Moore bound](https://web.math.princeton.edu/~nalon/PDFS/ahl1.pdf) sums all these endpoints, but each base label \(x\) has only \(q-1\) sheets separately.

Let \(P_\ell\) be the base matrix counting nonbacktracking walks of length \(\ell\), and \(S_\ell(x)\) the sum of counts from the two roots with the initial edge forbidden as above. Since an unrestricted walk that first crosses the initial edge becomes a restricted walk from the opposite root,
\[
 P_\ell(u,x)+P_\ell(v,x)=S_\ell(x)+S_{\ell-1}(x)\qquad(\ell\ge1).
\]
Consequently the named fiber contains
\[
 \sum_{\ell=0}^4 S_\ell(x)=(P_4+P_2+I)(u,x)+(P_4+P_2+I)(v,x)
\]
distinct endpoints. In a diameter-two Moore graph of degree \(d\), \(A^2=(d-1)I-A+J\). The nonbacktracking recurrence \(P_2=A^2-dI\), \(P_\ell=AP_{\ell-1}-(d-1)P_{\ell-2}\) for \(\ell\ge3\) gives \(P_3=(d-1)P_2\) and
\[
 P_4=(d-1)\big((2-d)I+A+(d-2)J\big).
\]
Thus \(P_4+P_2+I\) has diagonal entry 1, adjacent entry \((d-1)^2\), and nonadjacent entry \((d-1)(d-2)+1\). Taking \(x\) adjacent to \(u\) but different from \(v\) (hence not adjacent to \(v\)), we get
\[
 q-1\ \ge\ (d-1)(2d-3)+1.
\]
The least prime-power sizes meeting this necessary bound for \(d=2,3,7,57\) are \(3,8,71,6221\), respectively. For Petersen the sharper separate 57-cycle enumeration still gives 13; no existence of a representation at 71 or 6221 is asserted. In particular the degrees 7 and 57 gain a stricter lower bound from keeping the vertex label, with no additional cycle search.

## Exact simultaneous integral good primes for theta blocks

For a localization \(R=\mathbb Z[S^{-1}]\), call a representation unit-faithful if the normalized singleton and contact columns give the same bicircular matroid over \(\mathbb Q\) and at every residual prime \(p\notin S\). The two contact coefficients must be units, because their fundamental circuits against the singleton basis cannot lose an endpoint on reduction. Thus gains are \(R^\times\). Moreover every cycle determinant must be a unit, equivalently \(1-\prod g\in R^\times\). These conditions suffice: a selected pseudoforest decomposes into tree components with leaf pivots that are units and unicyclic components with the displayed cycle determinant; a component with more edges than endpoints cannot be independent in any field. This uses the basic [bicircular representation mechanism](https://www.sciencedirect.com/science/article/pii/0166218X9190001D).

Suppose each nonbridge block of the contact graph consists of \(d_B\ge2\) internally disjoint paths between two terminals (a cycle is \(d_B=2\)), and set \(D=\max_B d_B\), with \(D=1\) for a forest. Then the least set of primes to invert is exactly the primes \(p\le D\).

* Necessity: on each theta block the distinct terminal path gains must remain pairwise distinct in \(\mathbb F_p^\times\) at any retained prime, because each pair of paths makes a cycle. There are \(d_B\) of them, hence \(p-1\ge d_B\).
* Sufficiency: direct each terminal path consistently and assign its gain to be one of \(1,2,\ldots,d_B\) by weighting one edge and leaving the other edges at gain 1. All gains are units after inverting primes at most \(D\). Every cycle in that block compares two different path gains, whose difference is a nonzero integer of magnitude at most \(D-1\), also a unit after that inversion. Every simple cycle lies in a block, so no extra mixed-prime cost appears at cut vertices.

Thus for these graphs the smallest uniform integral localization is computed exactly by the maximum number of parallel path choices, rather than by an ad hoc product of every cycle determinant.
