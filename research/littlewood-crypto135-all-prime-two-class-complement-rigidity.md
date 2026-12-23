# Universal two-class complement support theorem in every prime characteristic

Ordered session 176/223; pinned crypto-notes manifest directory 000135 (manifest only). Independent modular incidence proof abstracting all the two-class residual matrices in characteristic5–19 audits.

Let f on d-subsets of v=k+d labels, k>d>=p-1, have zero unsigned sums over every (d+1)-subset, over a field of prime characteristic p. Suppose f is invariant under all permutations within each of TWO classes of labels C,E (sizes c,e). **Theorem:** if f is nonzero, its support is at least M=C(k+p-1,p-1). At equality, f is a scalar times the indicator of d-subsets containing a fixed (d-p+1)-subset (or constant if d=p-1). The fixed subset is one entire symmetry class when nonempty. Thus no two-class residual can beat or introduce a new equality shape at the complete-block threshold, for ANY prime.

## One-dimensional recurrence
Write f_x for the value on a d-subset with x labels from C and y=d-x from E. Valid x range [l0,u0]=[max(0,d-e),min(d,c)]. Each (d+1)-set count x gives
x f_(x-1)+(d+1-x)f_x=0.
Take any maximal consecutive interval [l,u] with f_x≠0. At the left endpoint, either l=l0 or d+1-l=0 in the field, hence y_l>=p-1. At the right endpoint, either u=u0 or u+1=0, hence x_u>=p-1. The endpoint claims follow from the row immediately adjacent to the interval when it is internal.

A single profile with x>=p-1 or x=c, and y>=p-1 or y=e, already supplies weight >=M. Indeed with free counts k_C=c-x,k_E=e-y, the factors C(c,x),C(e,y) each dominate C(k_i+p-1,p-1) (if k_i=0 use1). Product >=C(k+p-1,p-1) by the surjective addition of two weak compositions into p parts. Equality requires one k_i=0 (otherwise this surjection has multiple preimages) and the unsaturated selected count exactly p-1. Then the profile selects a whole class plus p-1 arbitrary elements of the other. No other nonzero profile can occur at equality.

## Long complement d>=2p-2
If the left endpoint has y<p-1, then it must be the saturated E boundary y=e (the other possibility x=0 gives y=d). The same profile has x>=p-1, and already works. Otherwise y_l>=p-1. If x_l>=p-1 or saturated, done. If not, move to the right endpoint. If x_u<p-1 then x_u=c (saturated C), and y_u>=p-1. Otherwise the interval contains x=p-1, where y=d-p+1>=p-1. In all cases there is a valid profile, proving the bound and equality form.

## Short complement d=p-1+r, 0<=r<p-1
If both classes have size >=p-1, then l<=r (left internal residue or l0) and u>=p-1 (right internal residue or u0). Thus the interval includes every x from r to p-1. Its total orbit weight is at least
T(c)=sum_{x=r}^{p-1} C(c,x) C(v-c,d-x).
On c∈[p-1,v-(p-1)] this expression is minimized at an endpoint. It is symmetric under swapping c and e, and transferring one element from larger class e to smaller c changes T by
C(c,r-1)C(e-1,p-1)-C(c,p-1)C(e-1,r-1)>=0
for c<=e-1, because the ratio C(s,r-1)/C(s,p-1) decreases with s. The r=0 case is the full subset sum. At c=p-1, force any fixed r labels of the smaller class and choose the other p-1 labels arbitrarily; all such sets lie in the interval, giving M choices. For r>0 there are strictly more balanced choices (choose a different r-subset of the smaller class and p-1 from the other), so equality impossible in this subcase.

If one class, say E, has size e<p-1, the other exceeds p-1 because k>d. The left endpoint must saturate E, since y_l>=p-1 otherwise impossible. The right endpoint satisfies u>=p-1. If e<r then this first profile has x=d-e>p-1 and already exceeds M by its binomial count. If e>=r, force r labels from E, choose any p-1 remaining labels; their x lies between d-e and p-1, within the support interval. Thus >=M, strictly if e>r (vary the forced set). Equality only e=r and the one saturated-E profile, the stated monomial. Symmetric for small C.

This theorem removes all two-class residual row reductions conceptually and explains why their only equality profile was the complete-block one in prior p<=19 audits. A general proof that other partitions cannot beat the threshold remains open.

Three roots: the earlier Ferrers rank/two-shore exact cases, signed cube matched intervals, and characteristic-dependent simplex completeness. The recurrence and weak-composition comparison are entirely characteristic-aware, not a real Gram PSD claim.
