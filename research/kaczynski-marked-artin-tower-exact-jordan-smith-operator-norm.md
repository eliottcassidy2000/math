# One marked multiplication operator: exact integral Jordan/Smith profiles and bounded archimedean norm

Extends [the sharp integral tower](https://github.com/eliottcassidy2000/math/commit/074953e12af92c48919f491b8b41cc9956663a43) and [same-frame adelic norms](https://github.com/eliottcassidy2000/math/commit/d0c7f20ccf64a420405af51a3189d8af7f5ce2b5). Write A_n=Z[x_i]/(C^n+J^n), G=product x_i. Let N denote multiplication by G on its explicit free integral basis, D=rank A_n, M=binom(n+d-2,d-1), S=M sum_i product_(j!=i)a_j, and Q=product a_i binom(n+d-1,d). Thus D=nS+Q. The operator is marked and compatible at all levels; it is nilpotent.

## Saturated images at every power

For 0<=k<=n, A_n/G^k A_n=R/(C^n,G^k), since J^n is divisible by G^n. The regularity before the J-cut and the product exact sequences show this quotient is Z-free of rank kS. Consequently rank N^k=D-kS and the image is saturated.

For k=n+v, v>=0, identify G^n A_n with R/L_n via the marked multiplication injection. Then G^k A_n corresponds to the monomial image G^v(R/L_n), which is spanned by a subset of the ordinary monomial basis of R/L_n. It is saturated there, hence saturated in A_n. In particular for all k, every nonzero Smith factor of N^k is 1.

For the exact ranks at v>=0, write v=a_i b_i+c_i, 0<=c_i<a_i separately for each i. The basis x^r X^alpha of R/L_n has r_i in 0,...,a_i−1 and sum alpha_i<n. Being divisible by G^v means alpha_i>=b_i+[r_i<c_i]. With the convention that binomial(possibly negative,d)=0 when the top<d, this yields
    rank N^(n+v) =
    sum over E subset {1,...,d}
      (product_(i in E)c_i)(product_(i notin E)(a_i-c_i))
      binom(n- sum_i b_i - |E| + d-1, d).
In particular rank N^k is explicitly known at every level without changing the lattice.

## Integral Jordan form, not just a rational decomposition

A nilpotent operator on a free Z-module with all images saturated admits an integral Jordan-chain basis. Here is a proof to make the integrality explicit. Choose a basis of the final nonzero image N^(m-1)M and lifts under N^(m-1). Their m-step chains are independent and primitive: after reducing at every prime their final nonzero vectors remain independent, so the usual descending chain argument over the residue field proves independence of all chain vectors. Let H be their span; this is a primitive invariant submodule. Over any field these maximal chains extend to a Jordan basis, so H∩N^kM has rank equal to N^kH, and the intersection equals N^kH integrally since that subchain lattice is primitive. Reduction at any prime also gives the same rank of H+N^kM as over Q, so the sums are primitive. Hence all images in M/H are saturated. Induct on rank, and lift the shorter chains from the quotient. If a chain lift w of length l has N^l w in H, this lies in H∩N^lM=N^lH, so subtract a suitable element of H from w to terminate the chain. The resulting integral basis proves the claim.

Thus the number of Jordan blocks of exact length l is r_(l-1)-2r_l+r_(l+1), where r_k=rank N^k. No prime-dependent change of the input marked module is required for this invariant. Number of blocks is r_0-r_1=S; since the first n rank differences are S, all blocks have length at least n. Lengths can grow linearly with n because the core monomial powers do.

## A nonsingular marked comparison with constant operator norm

For any fixed nonzero integer P take the single element P+G acting by T=P I+N. Its determinant is P^D. For each prime l, an integral Jordan block of length m gives Smith factors 1 repeated m-1 times, and P^m (the upper shift entry 1 supplies the unit minors). Therefore the local Smith valuation profile of T is:
- D-S zero entries;
- for every Jordan block of length m, one entry m*v_l(P).
This is an exact integral multiplicity and thickness law, not merely a conductor or determinant read.

At infinity use the previously constructed quotient polynomial l1 norm. Since each x_i has norm <=1, G does too; multiplication by P+G has operator norm <=|P|+1, independent of n. At every prime the same multiplication matrix is integral. Thus for a fixed prime dividing P the number of nontrivial Smith directions grows as n^(d-1), their magnitudes as n on average (D/S), while the intrinsic archimedean log operator norm is bounded by log(|P|+1). If one instead uses the explicit monomial coordinate norm, the previously proved distortion is O(n). The determinant height still equals D log|P|, exactly the expected product-formula cost; no global positivity or arithmetic conjecture is inferred.

This is a concrete compatibility test of the user's requested marked integral lift: one operator in one integral tower has an all-order admissible local Smith spectrum and a uniform archimedean operator norm. It remains a constructed local comparison model, not a functor from arithmetic varieties or a proof of the announced Stepanov inequality.
