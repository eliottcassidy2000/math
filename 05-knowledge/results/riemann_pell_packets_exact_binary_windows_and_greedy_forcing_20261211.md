# Exact binary windows for the signed Pell packets

Euler's Pell construction uses b_0=1, b_1=3, b_i=2b_(i−1)+b_(i−2). At stage i either take 1−X^(b_(i−1))+X^(b_i) or its reciprocal. Let F_k be any resulting signed product, L_k=sum of b_i for i=1,...,k (L_0=0), and S_N=1+X+...+X^(N−1).

**Exact window law.** All 2^k products S_N F_k are binary if and only if N is one of

    b_k, b_k+b_(k−1), ..., b_k+b_(k−1)+...+b_2, or any N>=L_k.

Thus the only positive lengths below L_k are the proper nonempty suffix sums. For example the law for k=4 is 41,58,65, or any N>=68. Any other length has an orientation with a negative coefficient at exactly position N. Each admitted window gives a complete residue system modulo N, and hence a family of homometric runner supports as well as a Ferrers fiber via the [unscaled complement identity](https://github.com/eliottcassidy2000/math/blob/9c8cfea57c193d30b570327cd8a8e0a734af8b2c/05-knowledge/results/hadamard_ferrers_exact_autocorrelation_fiber_spacing_20261211.md).

**Local optimality.** Once the first k Pell factors are in place, no next signed trinomial of degree less than b_(k+1) can support both reciprocal choices for all existing orientations, for *any* common window. The unique next degree-minimizer (up to reversal) is the next Pell trinomial. This is greedy forcing for the given prefixes, not global optimality among other initial choices, other signed polynomials, or arbitrary response fibers.

## Proof by common prefix sums

For each signed product take the prefix sequence f(n)=[X^n]F/(1−X), zero at n<0 and one at n>=L. All these sequences are binary. To see this inductively, use the expansion below for the known window b_i; if S_N F is nonnegative then f(n)−f(n−N)>=0, so each residue chain climbs from 0 to 1. Define C_i to be the set of nonnegative positions n with f(n)=1 for *every* orientation. The claim is

    C_0 = all nonnegative integers,
    C_i = {0} union (b_i + C_(i−1)).

Base i=1 follows from the two prefix strings, both zero at n=2, differing at n=1, and equal to one at n=0 and all n>=3. We also use that, at nonnegative positions, the common zero set for stage i is the reflection L_i−1−C_i restricted to [0,L_i−1]. Indeed reversal of the product sends f(n) to 1−f(L_i−1−n).

For stage i≥2 write a=b_(i−1), p=b_(i−2), b=a+p, d=a+b=b_i. With f at stage i−1 the two new sequences are

    g_a(n)=f(n)−f(n−a)+f(n−d),
    g_b(n)=f(n)−f(n−b)+f(n−d).

First establish sufficiency for window d+r with r in C_(i−1), using the already proved preceding stage. Both a and b are admitted preceding windows. For either c=a or c=b, expand

    S_N(1−X^c+X^d) = S_c + X^d S_(N−d) + X^(N+c) S_(d−c),  N>=d.

Multiplication by any preceding product preserves nonnegativity in each term: c,d−c are a,b; the middle is zero if r=0 and otherwise uses the admitted window r. Modulo X^N−1 the full product has one coefficient per residue (the factors have sum 1), so it is binary. In particular N=d establishes that the new prefix sequences are binary. Each admitted N is a common one by comparing f(N) to f(0).

To prove there are no others, consider 0<n<d. A common one there requires n in C_(i−1) and both n−a and n−b common zeros or negative. By induction n=a+r for r in C_(i−2). The nonnegative common zero set at stage i−1 is precisely its preceding common zero set plus the isolated point L_(i−1)−1, by reflecting the induction formula. Since r is a common one of stage i−2, it can be a common zero of stage i−1 only at r=L_(i−1)−1. But then r−p>=L_(i−2), and it is strictly below L_(i−1)−1, so it is not a common zero. This excludes the whole open region.

Now take n=d+r, r>=0 with r not in C_(i−1). Choose a preceding f with f(r)=0. If r+b>=L_(i−1), then g_a(n)=0 because f(n)=f(r+b)=1. In the remaining range r<L_(i−1)−b=L_(i−3) (empty at i=2 and i=3, interpreting L_0=0 and checking i=2 directly), the previous f(r) equals the stage i−2 sequence h(r), independently of the previous orientation. Choose h with h(r)=0 and use the previous larger negative exponent c=p+b_(i−3), at the previous degree a. At the two comparison positions the values are complementary:

    f(r+a) = 1−h(r+p),
    f(r+b) = h(r+p).

For the first identity use a−c=p and r+a>=L_(i−2); for the second use b−c=2p>=L_(i−2), b−a=p. Here r<c so f(r)=h(r). Whichever comparison is 1 forces g_b(n)=0 or g_a(n)=0. This closes the induction for C_i. An excluded window has coefficient f(N)−f(0)=−1 at position N in the windowed product.

Finally append 1−X^u+X^v with 0<u<v and 2u≠v, allowing both u and v−u. If some window worked for every orientation, the new sequences would again be binary by monotonicity along residue chains. Evaluating the new prefix sum at u for the first orientation gives f(u)−f(0); at v−u for the other it gives f(v−u)−f(0). Hence u,v−u are two distinct positive members of C_k. Its smallest two positive members are b_k and b_k+b_(k−1) (for k=1 they are 3 and 4). Their sum is b_(k+1), achieved by the Pell choice and only that choice at equality.

Exact bitset replay through k=8 confirms the common-one sets and the window test for all 4,032 positive lengths below the stage spans, across all orientations at each stage. In applications the witness of failure is local: an inadmissible window cannot be rescued by changing the interpretation of carries, because a specific coefficient is −1.
