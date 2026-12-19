# At most r consecutive Frobenius lattices are needed for the orbit sum

[Kaczynski's orbit-sum criterion](https://github.com/eliottcassidy2000/math/blob/0e0d378a70bb1938d9edbfd0addad26e93394a79/research/marked-projective-descent-all-ranks-exact-orbit-sum-smith-defect.md) minimizes every primitive Smith exponent using the complete Frobenius lattice orbit. The lattice degree f may be much larger than the projective rank r, but the computation does not need f conjugates.

Let L be a rank-r lattice, sigma a semilinear automorphism of finite order f, and S the sum of the orbit of L. Put S_j=sum_(i=0)^(j-1) sigma^i L. Let a be the dimension of the image of L in S/pi S. Then

    S_j = S for j >= min(f, r-a+1).

In particular the first min(f,r) consecutive translates always suffice. Moreover, the distinct rank increments of the residue images are nonincreasing: if W_j=(S_j+pi S)/pi S, then dim(W_(j+1)/W_j) <= dim(W_j/W_(j-1)) for j>=1, taking W_0=0. These are ranks in the final stable ambient lattice, not the Smith exponents of adjacent integral frames.

**Proof.** The automorphism acts semilinearly on S/pi S. There W_(j+1)=W_j+sigma(W_j) and sigma(W_(j-1)) lies in W_j. Thus sigma gives a surjection from W_j/W_(j-1) to W_(j+1)/W_j, proving monotonicity of the increments. If W_j=W_(j+1), W_j is stable, contains the original image, and therefore is all of S/pi S. Before saturation each step increases dimension by at least one. The initial dimension a is positive: otherwise each conjugate of L would lie in pi S and could not sum to S. Once W_j is full, S_j=S by Nakayama. Independently, f translates suffice by definition. In actual lattice computation, equality S_j=S_(j+1) is an early-stop certificate: sigma(S_j) lies in S_j, and iterating finite-order sigma gives equality and stability. Thus the algorithm need not know a or S beforehand.

**Sharp rank barrier.** For f>=r, choose a residue element alpha of degree f over F_p. In the standard residue space take v_i=(1,alpha^(p^i),...,alpha^((r-1)p^i)). Choose L as the inverse image of span(v_0,...,v_(a-1)) under reduction mod pi. Consecutive translates then add exactly one new residue vector at a time until the dimension reaches r: any r distinct consecutive conjugates give a nonzero Vandermonde determinant. The complete sum is standard, and exactly r-a+1 consecutive translates are necessary. This includes a sharp r-translates example with a=1.

The cutoff concerns complete marked lattice images, not observing only their consecutive Smith lists. It is local unramified lattice descent in the cited setting; it gives no cross-prime comparison or global shtuka construction.
