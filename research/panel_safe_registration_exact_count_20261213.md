# Count all registrations that preserve two visible character panels

Apply the [affine-support criterion](https://github.com/eliottcassidy2000/math/commit/e2871b2eb513e98a968ea4a49ab0409d4f914135) to a uniform address in F_p^n. Fix two surjective affine panel reads to F_p^r and F_p^s. An address permutation is safe if the joint pair of panel reads (first on the original address, second on its permuted image) is uniform on an affine subspace. This counts registrations, not tensor networks.

Write N=p^n, A=p^r, B=p^s. Let ell be the dimension of the common quotient visible in both panels. For every max(0,r+s-n)<=ell<=min(r,s), the exact number of safe permutations with this ell is

    [r choose ell]_p [s choose ell]_p |GL_ell(F_p)| p^ell
        * ((N/A)!)^A ((N/B)!)^B / ((N p^ell/(AB))!)^(AB/p^ell).

Sum these terms for the full count. The ell=0 factor in front is 1.

## Relation count and actual label count

If an affine relation projects onto both panels, its direction subspace is a fiber product over a common linear quotient: its annihilator has dimension ell and injective projections to both dual panels. Choose the two ell-dimensional subspaces of these duals, a linear isomorphism between them, and one affine phase out of p^ell possibilities. This gives exactly the prefactor and support size AB/p^ell. The distribution on that support requires exactly mu=N p^ell/(AB) labels from each occupied input-output cell; it is impossible unless mu is an integer.

For each input fiber, split its N/A distinguishable addresses into exactly those matched output cells. For each output fiber assign the chosen addresses to its N/B distinguishable output addresses. The first operation contributes ((N/A)!)^A/(mu!)^(AB/p^ell) and the second contributes ((N/B)!)^B. Distinct affine relations have disjoint permutation counts because the permutation specifies its full incidence table.

## The eight-address contrast and the large hidden fiber

At p=2,n=3,r=s=2, ell=1 contributes 18*256=4608 and ell=2 contributes 24*16=384. Exactly 4992 of the 40320 registrations are therefore safe, or 13/105. An exhaustive permutation replay confirmed both cells. All 1344 affine permutations are safe, but 3648 further nonlinear registrations are safe for these particular panels.

For fixed p,r,s>=1 and n increasing, the ell=0 full rectangle eventually fits and dominates. Any ell>=1 term has the exponential penalty p^(-ell*N) relative to N!, times at most a fixed power of N and a constant. Stirling's formula then gives

    Pr(safe) ~ A^(A(B-1)/2) B^(B(A-1)/2) (2*pi*N)^(-(A-1)(B-1)/2).

Thus safe registrations for fixed proper panels are polynomially rare in the number of addresses, not exponentially rare. Within that rare class the generic safe relation has no common quotient at all; keeping a prescribed visible quotient costs the additional exponential factor. This separates the scalar affine-no-go on the full bank from the combinatorics of the actual observed panels.
