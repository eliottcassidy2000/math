# The exact first order of the twisted deficit fringe

[Hadamard's square-root onset](https://github.com/eliottcassidy2000/math/commit/0c98087c8e50f6ebf5cad2d88b59dffa84a18643) finds a first twisted mode within a constant of sqrt(t). There is an exact eventual answer. For every integer t>=1,000,000, let n_0 be the least integer with

    n_0 = 4-2t mod 8,       n_0 >= (9+sqrt(49+16t))/4.

The even orders supporting an odd-excess twisted mode at deficit t are exactly n_0, n_0+8, n_0+16, ... . In particular the ceiling quadratic and the congruence are the only eventual obstructions. This is a statement about the weighted switching spectrum.

## Necessary denser lower bound

Write the omitted-edge count as n/2+r, with r odd, and t=2r-n/2. The retained graph G is Eulerian and has odd edge count j. The trivial orientation character of its complement is equivalent to chi_G=sgn on its stabilizer. Thus G has at most one isolate, and consequently at least n-1 edges. Since j=(n^2-(5/2)n-t)/2, this says t<=n^2-(9/2)n+2. It supplies the indicated quadratic lower bound. The parity equation for odd r gives the residue n=4-2t mod 8. For the first n in that class passing the lower bound, the previous n-8 fails, which implies j<9n-51. In particular all that is needed is a sign-compatible Eulerian retained graph at any odd j in [n-1,9n), for n>=1000.

## A band of exact constructions

At j=n-1, use independent polygons and one isolate. For n=0 mod 4 take the single (n-1)-cycle. For n=2 mod 4 take lengths 3,7,n-11, all distinct and 3 mod 4 at the orders here.

For higher j, attach every petal to one common root, and allow one isolate. Rooted cycles may have length 3 mod 4 (with repetitions), or length 2 mod 4 (without repeats). Rooted complete petals K_(2k+1) of odd order are allowed with any repetition. Indeed a rooted cycle's reflection has the desired sign exactly in those residue classes, same-type exchanges have even free-vertex block for odd petals, and the complete-graph orientation character equals the vertex sign under every permutation that fixes its root. Different block types cannot be exchanged. There is only one root cut vertex, fixed by every automorphism. Consequently all constructed supports pass the exact sign test.

Set the baseline

    B = (3n-6)/2       if n=0 mod 4,
    B = (3n-16)/2      if n=2 mod 4.

For n-1<j<=B, put m=j-n+2. Use m petals with one isolate so that the number of active vertices is j-m+1=n-1. If n=0 mod 4 begin with all triangles; the remaining j-3m is nonnegative and divisible by four. If n=2 mod 4 use two even petals of lengths 6,10 and all the others triangles; now j-3m-10 is nonnegative and divisible by four. In both cases add the remaining amount to the length of an odd petal. At least one odd petal exists since j>=n+1.

For B<j<9n keep the same mandatory even petals (none or 6,10). Fill the remaining new vertices in pairs, each unit normally one triangle. An optional 7-cycle replaces three triangles and lowers the baseline by two. Choose this option exactly when needed to match j modulo four. If it is selected write b=1, otherwise b=0. The required increment is now 4T=j-B+2b. Replacing k triangle units by K_(2k+1) raises the edge count by 4 binom(k,2). Use the explicit small kit

    floor(T/66) copies of K_25,     (T mod 66) copies of K_5.

They consume at most (2/11)T+130 triangle units. The available number is at least (n-22)/2. Since T<(7.5n+10)/4, the kit fits for every n>=1000, and unused units stay as triangles. All degrees and the active count are exact. This supplies every odd edge count in the stated band.

Finally, the successful omitted graph at n_0 has trivial orientation character. Append two claws as omitted components. Their orientation is unchanged under all internal and block symmetries, and this adds eight vertices, six omitted edges, and two to r. It keeps the deficit t fixed and r odd. Iteration gives the whole progression; necessity rules out every order below it or in another residue class.

The petal arithmetic was independently checked on 214,200 odd target edge counts across even orders 1000 through 1100. The proof itself gives the full eventual range.

Archive cross-checks: the [parity-routed triangular-number decomposition](https://github.com/eliottcassidy2000/math/commit/17eca360f59d50a7f18e8e325db16a87a6f6bc91) suggested using binom(k,2) as the exact increment; the [affine odometer periodic-tail lift](https://github.com/eliottcassidy2000/math/commit/ba38e820460c32277dc68427ed61dbb98db573fe) suggested proving the initial address and then preserving the tail stride; the [summand/Fermat/Zeckendorf graph](https://github.com/eliottcassidy2000/math/commit/892678d380afefece009d99b39445e2add9cb201) suggested using one large additive unit plus a bounded exact remainder.
