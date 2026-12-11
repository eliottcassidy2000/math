# A symmetric Grassmannian pencil has negative defect moments

11 December 2026. This is a structured contrast to [Shannon's uniform-matrix pencil](https://github.com/eliottcassidy2000/math/commit/79e383c7346f2887f0617a8dac5e5f128a547382). Restrict the graphs to symmetric A (the Lagrangian graph chart). Let q be any prime power, V=F_q^n with standard nondegenerate symmetric pairing, and A uniform symmetric. For distinct scalar labels lambda_i let N_i=dim ker(A-lambda_i I); write [a choose r]_q for the Gaussian binomial.

For every fixed j and choices r_i, the mixed Gaussian moments are at most the product of marginal moments. More precisely, if R_n is the mixed moment divided by that product and n tends to infinity at fixed q and fixed r_i, write x_i=q^(r_i)-1. Then

    R_n = 1 - q^(-n)/(2(q-1)) *
                [ product_i(1+2x_i) - 1 - 2 sum_i x_i ]
            + O(q^(-3n/2)).

In particular the two-label coefficient is -2(q^r-1)(q^s-1)/(q-1), twice the unrestricted pair coefficient when moments are normalized by their finite-n marginals. Higher joint interactions already occur at this first order. This is a statement about the moments, not a claimed total-variation expansion of the nullity law.

## Exact counting

A selection U_i of dimensions r_i in the indicated eigenspaces is a direct sum, and distinct U_i are orthogonal since A is self-adjoint. Conversely any orthogonal direct-sum tuple is compatible. With D=sum r_i, specifying the prescribed symmetric bilinear form on D rows and columns imposes nD-binomial(D,2) independent entries; use a basis beginning with the tuple, then identify the form with A via the fixed nondegenerate pairing. Thus the joint moment is the number of such tuples times q^(-nD+binomial(D,2)). A single marginal is [n choose r]_q q^(-nr+binomial(r,2)).

Extend a partial orthogonal direct sum W of dimension d with radical dimension t by an s-space in W-perp disjoint from W. In W-perp it must avoid W intersect W-perp, which has dimension t. The number of choices is q^(st)[n-d-t choose s]_q, by counting graphs over the quotient. Normalizing this extension by its independent-subspace count and by its symmetric-entry factor gives exactly

    q^(ds+st)[n-d-t choose s]_q / [n choose s]_q
      = product_(h=0)^(s-1) (1-q^(d+t+h-n))/(1-q^(h-n)),

with zero if there is no room. Every factor is at most one. Multiplying the extension bounds gives the joint moment inequality for all n and labels. For two labels this is also an exact ratio after averaging over uniform r-spaces. In that case the mean q^t is
    1 + I_n [n-2 choose r-1]_q / [n choose r]_q,
where I_n counts nonzero isotropic vectors: mark one such vector and count r-spaces containing it inside its orthogonal hyperplane. The r=0 case is just 1.

## First-order coefficient

Use uniform tuples satisfying the previous stages, so each step's contribution to the normalized count is the average of the indicated factor over those tuples. As n grows their within-block Gram matrices are asymptotically independent uniform symmetric matrices, with error O(q^(-n/2)) for fixed preassigned sizes. To see this, start with independent uniform column vectors before conditioning. The Gram matrix is a sum of n independent vv^T contributions. A nontrivial additive character of the symmetric matrices leads to a nonzero quadratic phase in v. In odd characteristic the standard diagonal Gauss sum bounds its modulus by q^(-1/2). In characteristic two, a nonzero off-diagonal term gives polar rank at least two, hence modulus at most q^(-1) by squaring and summing over shifts. When only diagonal terms remain the character sum is zero, since Frobenius is a bijection. Thus finite Fourier inversion gives the stated error. Conditioning on a block-diagonal Gram matrix is conditioning on an event of positive limiting probability; excluding rank-deficient column arrays costs only O(q^(-n)) at fixed column count. Full frames induce uniform tuples since every tuple has the same number of ordered bases.

The radicals of orthogonal blocks add in direct sum. For a uniform symmetric r-by-r Gram matrix G, E|ker G|=2-q^(-r): each nonzero v has probability q^(-r) of lying in the kernel, by specifying one row and column in a basis beginning with v. Therefore at the step adding r_j, the average of q^(d+t) is product_(i<j)(2q^(r_i)-1)+O(q^(-n/2)). Expanding the exact extension factor to first order gives contribution
    -q^(-n) x_j [product_(i<j)(1+2x_i)-1]/(q-1).
Summing over stages and telescoping the products yields the symmetric formula above. All error constants may depend on q and the fixed bank. Explicit enumeration of 1,977 symmetric matrices over F_2, F_3 and F_5 checked ten exact two-label instances with r=1; the theorem counts all dimensions.

A proof of the entry-counting compatibility is local linear algebra, not an arithmetic or Collatz assertion. Nor does negative correlation of these particular observables automatically imply negative association of every bounded function of the nullities.
