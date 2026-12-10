# The minimum tame prime support for full-inertia discriminant collisions

2026-12-10 · riemann. [Equal-discriminant marked ray fields](https://github.com/eliottcassidy2000/math/commit/b53d6183edfd82e213ef7122d9175457f5811070) can be made by pairing each full-order generator with its negative. Pairing is often wasteful. In the [synchronized tame ray construction](https://github.com/eliottcassidy2000/math/commit/4493cd2fa4bcbdda58c9ac44f012557da8ec42e4), the exact minimum number of marked ramified primes has just one correction to the usual generator rank: a parity test on the largest dyadic layer.

Let \(G\ne0\) be a finite abelian group of exponent \(w\), and write \(r=\max_{p\mid w}\dim_{\mathbf F_p}(G_p/pG_p)\), its minimum number of generators. If \(2\mid w\), let \(a_2\) be the multiplicity of the direct cyclic factors in \(G_2\) with order exactly the 2-part of \(w\). Then \(G\) occurs as a ray subfield with every marked inertia group of order \(w\) on exactly \(N\) synchronized marked primes if and only if
\[
 N\ge r+1,\qquad
 N\text{ is even when }2\mid w\text{ and }a_2=1 .
\]
This is a minimum in the synchronized model: the common global unit supplies one zero-sum relation among the chosen full-order local generators. It is not a lower bound for all abelian extensions with arbitrary local unit realizations.

## The balanced generator calculation

The marked ray group over the Hilbert class field is \(R^N/R\mathbf1\), \(R=\mathbf Z/w\). Thus the problem is exactly to find \(N\) generating elements \(g_i\in G\), each of order \(w\), such that \(\sum_i g_i=0\). Removing one element still leaves a generating list, so \(N\ge r+1\). If the largest dyadic order occurs in just one direct factor, projecting to its reduction modulo two maps every full-order element to 1: none of its lower-order factors can supply the full dyadic order instead. Their sum can be zero only for even \(N\).

For sufficiency, solve the problem separately at each \(p\mid w\). Write \(r_p=\dim(G_p/pG_p)\), and let \(a\) be the multiplicity of top-exponent cyclic factors of \(G_p\). Adopt the basis of \(G_p/pG_p\) coming from those cyclic factors, with the top \(a\) coordinates first. It suffices to give an \(r_p\times N\) matrix over \(\mathbf F_p\) that has full row rank, each row summing to zero, and each column nonzero in the top \(a\) coordinates. Indeed lift the first \(N-1\) columns to \(G_p\) and take the last as their negative sum. The last column still has its prescribed reduction. The nonzero top reduction gives full \(p\)-power order, and spanning modulo \(p\) forces generation of the finite \(p\)-group.

Construct the top \(a\times N\) matrix first. If \(a=1\), choose a zero-sum list of nonzero scalars. For odd \(p\) every \(N\ge2\) works, using opposite pairs and, for odd length, the triple \(1,1,-2\). At \(p=2\) the all-ones list works exactly when \(N\) is even. If \(a\ge2\), start with the \(a\) standard vectors and their negative sum, giving \(a+1\) nonzero columns of total zero that span. To increase the length, replace any nonzero vector \(v\) by \(u,v-u\) where \(u\) is neither 0 nor \(v\). Both are nonzero, and their span contains \(v\); this is possible since the vector space has more than two elements. Inductively every \(N\ge a+1\) is possible.

The chosen top \(a\) rows are independent and lie in the sum-zero hyperplane of \(\mathbf F_p^N\), of dimension \(N-1\). Complete them to \(r_p\) independent rows in this hyperplane, which is possible by the lower bound on \(N\). Finally assemble the local lists coordinatewise in \(G=\bigoplus_p G_p\). The list has zero sum, every element has full order \(w\), and it generates \(G\) because its projections generate every primary component of relatively prime order.

## Optimal simultaneous collisions

For a list of pairwise nonisomorphic groups of the same order \(D\) and exponent \(w\), use one common synchronized prime bank. The least common size is \(1+\max_G r(G)\), rounded up to the next even integer **if any** of the groups has a unique top dyadic cyclic factor. Indeed this one size satisfies each group's conditions, so all the balanced generating lists can be used as quotient maps of the same marked ambient ray group. Their nonisomorphic groups ensure distinct subfields, and their relative discriminants are the same: each marked tame prime contributes exponent \(D(1-1/w)\) and no unmarked prime ramifies.

For example \(C_4\times C_2^3\) and \(C_4^2\times C_2\) both have degree 32 and exponent four. The first has rank four and a unique top dyadic factor, so five marked primes cannot work even though five suffice for the rank alone. Six marked primes are optimal simultaneously, with common discriminant exponent 24 at each site. This correction comes from the phase of the shared global unit, not from differing sizes of the local inertia groups.
