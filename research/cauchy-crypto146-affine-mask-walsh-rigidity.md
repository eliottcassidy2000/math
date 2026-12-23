# Exact affine-difference mask rigidity for symplectic Walsh matrices

Ordered cycle 000146 (187/223). Read [source README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000146-inner-product-depth-two-threshold) and the opening tex/rigidity.tex block-rank algebra. The following is a special restricted real matrix perturbation theorem, not unrestricted rigidity or a threshold-size or PH separation claim.

Let V=F_2^n, n=2t, with nondegenerate alternating B and quadratic refinement q. Let H(x,y)=(-1)^B(x,y), equivalent to the usual Walsh matrix by relabeling columns. Conjugating on both sides by diagonal signs (-1)^q(x) turns H into convolution by f(z)=(-1)^q(z), since q(x+y)=q(x)+q(y)+B(x,y). Fix an affine difference mask a+D, D a subspace of dimension d. Allow a real arbitrary convolution correction e(z) supported on a+D, i.e. H's chirp-conjugated form may change only entries with x+y in a+D, and the correction is constant on each difference. This is at most a 2^(d-n) fraction of entries. Write U=D^perp for the symplectic complement, u=n-d, and let B restricted to U have rank 2s and radical dimension r=u-2s.

## Exact minimum and number of optimizers

The least possible real rank is

    (2^n - 2^(d+s))/2.

The number of distinct optimal real convolution corrections is exactly

    2^(2^d - 2^(d-r)).

In particular optimal coefficients may be chosen dyadic rational. Both results hold for every affine translate of D.

Proof. Fourier transform using the B-characters diagonalizes every convolution matrix. Completing the square shows fhat(v)=(-1)^q(v) fhat(0), where |fhat(0)|=2^t. (The square of the Gauss sum is 2^n by summing over differences and using nondegeneracy.) For any e supported on a+D, ehat(v)=(-1)^B(v,a) times a scalar depending only on v+U. Conversely every independent real choice for those 2^d scalars is possible by ordinary inverse Fourier transform on D.

Thus each coset C of U independently contributes its minority sign count to the minimum rank, by taking its scalar to cancel the majority of the signs (-1)^(q(v)+B(v,a)) on C. The maximum number of cancellations is the majority; choosing anything other than the two possible signs cancels nothing. An exactly balanced coset gives two optimal scalar choices; all other cosets give one.

On C=v+U the quadratic has alternating form B|_U. Its signed sum is zero unless the linear restriction to radical R=rad(B|_U) vanishes; this restriction is q(w)+B(v+a,w) for w in R. Nondegeneracy of B on V implies every linear character on R is realized by some v, and the condition is constant on cosets of U, so exactly 2^(d-r) cosets pass. Each passing coset has absolute sum 2^(u-s) by reducing to its nondegenerate quotient and multiplying by 2^r. Hence the sum of absolute coset signs is 2^(d-r+u-s)=2^(d+s); the rank formula and tie count follow. The selected Fourier scalars have magnitude 2^t, so inverse transform produces dyadic rational coefficients.

## What geometry changes the tariff?

For fixed d the largest possible s is floor((n-d)/2) and smallest is max(0,n/2-d). Both attained: use symplectic coordinate pairs and, where needed, single isotropic axes. Consequently the best editable mask of that size has minimum rank (2^n-2^(d+floor((n-d)/2)))/2, while the worst has minimum rank (2^n-2^max(d,n/2))/2.

For d=0, only a single difference diagonal is editable, yet the optimal scalar shift gives exact rank (2^n-2^t)/2 (the smaller eigenspace of the bent chirp). For d=t, a Lagrangian mask of size 2^t still has the identical rank tariff as d=0, whereas a maximally symplectic mask is strictly more effective for t>=2. For d=n-1, the rank is exactly 2^(n-2). This illustrates why equal mask cardinalities need not carry equal information.

## Exact checks

For n=2,4,6, enumerate every binary subspace U by starting with {0} and adjoining v outside U to make U union (v+U), deduplicating sorted element sets. Use B((x,y),(x',y'))=x·y'+x'·y and q(x,y)=x·y. Compute radical by exhaustive pairings and the signed sums on all cosets. The 5,67,2825 subspaces (2897 total) all satisfy sum_C |sum_{z in C}(-1)^q(z)|=2^(d+s). The proof handles arbitrary affine translates and all higher dimensions.

## Crosswalk

* [S22 tournament Clifford Gauss sum](https://github.com/eliottcassidy2000/math/commit/0cd0a23e2c160d29308308aa6af9f95f43396300) recognizes triangle parity as quadratic binary phase. Here the same radical mechanism gives the exact price of preserving an entire family of Walsh eigenvalues.
* [Punctured Walsh second-best bent rigidity](https://github.com/eliottcassidy2000/math/commit/1c5ef09b7782da28af33b4e0e0e95682f7fee82b) prices a one-point perturbation of a sign tape. Our corrections are real and constrained by a difference mask; the maximizers arise by independent majority cancellation on dual cosets rather than sign flips.
* [Half-turn independent Walsh coordinate dimension](https://github.com/eliottcassidy2000/abstract-structures/commit/a200fbc2d388cd3c863751144cd9bd29d1357d7e) classifies free and twisted orbits. The analogous independent coordinates here are the dual coset Fourier scalars, but orbit counts alone do not reveal the radical-balance veto.
* [Peer matching cut covariance and Hadamard tight banks](https://github.com/eliottcassidy2000/math/commit/0b85e20df48398b136c7f9a79ba9eb968a53ec37) derives rigidity from overlap geometry. The present explicit mask geometry exhibits a precise rank discrepancy at equal mask sizes, with no assertion about arbitrary dense perturbations.

A possible future bridge to tournament tilings or arithmetic tensor geometry is to retain the full marked symplectic difference mask rather than a scalar error budget. This is a restricted theorem; arbitrary entry errors or unequal sign-preserving errors need not obey it.
