# One fair block and one fixed biased block: exact positive TV limit

The [fixed-bias collision floor](https://github.com/eliottcassidy2000/math/blob/a218dac4fc3d9938efed798233f6bad1dce3a161/research/heraclitus-hardy-mersenne-one-fair-one-biased-collision-floor.md) leaves open whether its nonzero chi-square defect is caused by rare heavy residues. It is not. Independently choose two L-bit words with respective exact weights L/2+o(√L) and p_L L, where p_L→p∈(0,1). Reduce their sum modulo q=2^L−1. For uniform a modulo q let f_L(a) be the likelihood ratio of the resulting law to uniform. Put
     
    h=p(1−p),  ρ=(1−2p)^2(1−2h)/(1+2h).
     
Then, for Z standard normal,
     
    f_L(a) ⇒ (1−ρ)^(-1/2) exp(−ρ Z² / (2(1−ρ))).
     
For ρ>0 the **total variation limit** is
     
    2[Φ(z*/sqrt(1−ρ))−Φ(z*)],
    z*²=−(1−ρ)log(1−ρ)/ρ.
     
At p=1/2 it is zero. At p=1/4 it is approximately **0.02918**. This is a distribution over uniformly selected residue labels; the limiting likelihood ratio is not a Gaussian random variable.

## Joint moments from a common output tape

For any fixed k, share one output word a and sample k independent Bernoulli(p_L) input words Y_j before conditioning. For each let X_j=a−Y_j mod q. Away from word-representation endpoints these equations uniquely specify the X_j, and the Bernoulli probability for Y_j has no further twist. Write N_X=binomial(L,w_X). If A_k denotes the probability that all k X weights and all k Y weights are the prescribed ones in this common-output experiment, then exactly with canonical residues
     
    E_uniform f_L^k = (q/N_X)^k A_k / Pr(Bin(L,p_L)=w_Y)^k.
     
Counting with all 2^L output words and all cyclic carry histories rather than canonical residues changes A_k by O_k(2^−L). The duplicate output word is just one label. A second representation of an X_j can occur only when it represents zero, hence when a is Y_j modulo q, of probability at most 2/2^L under a uniform output word. The same exponentially small error holds for marginal laws of any fixed subset of copies produced by the larger trace. Thus polynomially weighted derivatives up to any fixed order, or probabilities of the central weight constraints, are unaffected on their natural scales.

## Aperiodicity for all k, not just two copies

Use the cyclic addition state (c_1,…,c_k)∈{0,1}^k. At each column sample a common fair output bit a, independent biased bits y_j, and set x_j by parity from x_j+y_j+c_j=a+2c'_j. Mark all 2k input bits in the trace. A column with a=1 and all y_j=0 synchronizes every carry to zero. From zero a column with a=0 reaches any prescribed carry state by choosing y_j accordingly. Hence the unmarked chain is primitive.

Starting with the synchronizing column, append two columns a=(0,1). The baseline all-zero y choices end at state zero. Changing y_j only in the first of these two columns increases its total Y count by one and leaves its X count unchanged (the two X bits swap). Changing y_j only in the second increases that Y count by one and decreases its X count by one. All these paths return to the same state, and their increment differences, for each j, generate the full integer lattice on the two marked coordinates. Each path has probability bounded below for fixed k and interior p. Sharing disjoint positive pieces of baseline path weight among the comparisons gives a strict absolute row-sum contraction for every nontrivial torus frequency, uniformly away from zero. In a neighborhood of zero the same comparison gives a deficit bounded below by a constant times the squared phase length. This is the aperiodicity check needed for a [spectral local limit argument](https://herve.perso.math.cnrs.fr/HP-Nag-Guiv-Hal.pdf), and does not rely on extrapolating two-copy moments to a growing number of copies.

## The same covariance in every pair

The primitive transition gives an analytic simple eigenvalue near zero. Its log gradient and Hessian are the limiting per-column means and covariances. The single-copy marginals have the independent fair/biased covariance diag(1/4,h): uniform a makes X uniform independently of Y, up to endpoint errors described above. Any two-copy marginal is exactly the limiting two-copy common-output model. This is the four-count collision trace in the cited floor calculation: sampling two independent fair X words and two biased Y words and requiring equal residues weights each compatible realization by an extra factor 2^−L relative to the common-output trace, up to the same zero-residue duplication. Thus its marked Hessian gives only one type of cross covariance: ρ/4 between distinct X counts, and zero in the other cross entries. These marginal identities determine the entire limiting Hessian for every fixed k. It is positive definite, with determinant relative to the independent Hessian equal to
     
    (1−ρ)^(k−1)(1+(k−1)ρ).
     
For clarity, Fourier inversion of the trace near zero gives the Gaussian with this Hessian by setting the 2k frequency vector equal to L^(-1/2) times a fixed vector and expanding the analytic eigenvalue. Other eigenvalues and the portion away from zero are negligible by primitivity and the three-column estimate. The weight constraints lie at o(√L) from the mean in the X coordinates and at the mean in the Y coordinates. Dividing that Gaussian local probability by the independent-binomial local probabilities in the moment identity gives
     
    lim E_uniform f_L^k = [(1−ρ)^(k−1)(1+(k−1)ρ)]^(-1/2).
     
These are exactly the moments of the displayed bounded random variable, by a one-dimensional Gaussian integral. Tightness and uniform integrability of each kth power follow from the moment at k+1; the bounded limiting candidate is moment-determinate, proving the distributional claim. Uniform integrability of |f_L−1| then gives the TV limit. To evaluate it, the likelihood exceeds one just on |Z|<z*, and weighting the normal density by the likelihood replaces its variance by 1−ρ. Subtract the two probabilities of this interval.

Direct integer convolution at p=1/4 and L=4,8,12,16 gives TV approximately .26667,.16615,.11909,.08787 respectively; these small lengths are consistency checks rather than asymptotic fits. The limiting value above comes from all fixed moments, not from assuming chi-square convergence implies TV separation. This is an integer residue law and does not insert either prime indicator in the Hardy–Littlewood test.

AI-assisted research.
