# Rule30 trimer edit graph: matching diffusive lower spectral gap

2026-12-22. Completes the order of the gap in [Erdős's diffusive upper bound](https://github.com/eliottcassidy2000/math/blob/a0a7ab453642e16a03c967826209c4c82c419685/research/erdos-rule30-trimer-edit-diffusive-spectral-gap-upper-bound.md) for the [trimer-charge one-bit graph](https://github.com/eliottcassidy2000/math/blob/cb7971938f106d7776256265e2cc44d010d15dea/research/rule30-one-bit-two-lift-trimer-charge-components.md). The actual graph admits long slides as well, per [Shannon's degree law](https://github.com/eliottcassidy2000/math/blob/87f1abbd601e53ce28162fbf784c599c973c8237/research/shannon-rule30-trimer-edit-full-edge-degree-generating-law.md). We use only adjacent slides and color flips for the lower bound.

**Theorem.** Let k/n tend to alpha in (0,1/3), and m=n-3k. The combinatorial Laplacian spectral gap of the literal named-word one-bit component of charge k is Theta_alpha(n^-2). For the uniform physical-bit proposal chain with rejection (off-diagonal transition 1/n per legal bit flip) the gap is Theta_alpha(n^-3), hence relaxation time Theta_alpha(n^3). The lower bound is uniform for alpha in any fixed compact subinterval of (0,1/3). This is a graph-edit mixing theorem, distinct from inverse-stack raw-drive mixing or stable impulse dynamics.

The crucial issue is the named physical circle: simply compressing trimers into particles can leave an extra global phase, and a permanently tagged monomer might have a much slower motion. We avoid that obstruction by averaging over all actual monomer anchors and proving their resampling chain has a constant gap.

## 1. The anchored slice is a colored path exclusion process

Use the unique parsing of a mixed-charge word into m monomers 0 and k trimers 110/111. Condition the uniform measure mu on site i being a MONOMER tile (not just a zero bit), obtaining mu_i. Cut the circle just after this monomer and keep it fixed. The remaining linear tiling is exactly a uniformly chosen path of N=m+k-1 compressed sites, k of them occupied by trimers, and independent fair colors on the k trimers in their left-to-right order.

Use the reference local path process, with rate one for every adjacent particle/hole exchange (preserving the particlular trimer's color) and for every color flip. It is a Cartesian product of path exclusion on k-subsets of N with the k-dimensional bit cube, since adjoining exchanges preserve trimer order.

For completeness the path exclusion Poincare bound is elementary. On uniformly sampled k-subsets S of [N], the unnormalized complete-graph transposition Laplacian has gap N. Indeed in the nested spans of f_A(S)=1[A subset S], |A|<=r, its action is
L f_A = r(N-r+1) f_A -(k-r+1) sum_{i in A} f_(A\{i}).
This follows by evaluating at S containing A, missing one element, or missing more. Thus the successive quotient scalar is r(N-r+1), at least N for 1<=r<=k<=N-1; the full k-subset indicators span all functions. By self-adjointness the positive spectrum is bounded below by N. To compare to adjacent transpositions, express (u,v) as a path of at most 2N adjacent swaps each crossed at most twice. At each step the intermediate permutation preserves uniform measure. Cauchy-Schwarz bounds the complete-graph Dirichlet energy by N^3 times the adjacent one, since an edge i lies on at most 2i(N-i) such traversals. Hence Var<=N^2 E_path. The bit cube gap is 2, so tensorization gives the same Poincare order for the product.

Each reference move uses at most two literal one-bit moves in the anchored slice: the slide 111|0 <-> 0|110, with a color flip before or after if required to preserve color. Each real slide edge is used by at most two reference exchange paths (the two colors), and a real color flip can be used only in a neighboring exchange at the same trimer, on either side, in addition to its own reference edge. Congestion is bounded by an absolute constant and path lengths <=2. Thus for the actual local edit energy E_i restricted to both endpoints in the anchored slice,
Var_(mu_i) f <= C n² E_i(f,f).
All moves avoid the distinguished monomer, so this comparison makes no assumption about transport of its label.

## 2. The random monomer anchor has a constant spectral gap

Sample a word from mu and choose uniformly one of its m actual monomers. The anchor is uniform on [n] by cyclic symmetry. The conditional law given anchor i is mu_i. The induced Markov kernel on anchors is
Q_ij = mu(j is monomer | i is monomer)/m.
We prove uniform minorization of Q².

For d in [n/8,7n/8], condition on monomer at 0. Let r_1,...,r_m count trimers between consecutive monomers, in cyclic order from 0. They are a uniform weak composition of k into m (the colors have constant multiplicity 2^k). The position of the ell-th following monomer is ell+3 S_ell where S_ell=sum of the first ell gaps. Thus the event that d is a monomer is the disjoint union over ell=1,...,m-1 with ell≡d mod3 and t=(d-ell)/3 that S_ell=t. Exact probability:
Pr(S_ell=t)=
 binom(t+ell-1,ell-1) binom(k-t+m-ell-1,m-ell-1) / binom(k+m-1,m-1).
For ell within sqrt(n) of ell_0=d*m/n, both ell and m-ell are bounded below by constants times n, uniformly in the stated alpha range. Also
t-k*ell/m=(d-n*ell/m)/3=O_alpha(sqrt n).
All t,k-t are proportional to n. Consequently every such admissible summand has probability >=c_alpha/sqrt n. Here is a direct Stirling verification: replace binom(t+ell-1,ell-1) by ell/(t+ell) times binom(t+ell,ell), and the other two factors similarly. All extra ratios are bounded above and below. The entropy exponent of the quotient is
(t+ell) H(ell/(t+ell))+(k-t+m-ell) H((m-ell)/(k-t+m-ell))-(k+m) H(m/(k+m)).
At t=k*ell/m this is zero, its first derivative is zero, and its second derivative is O_alpha(1/n) uniformly over the window. Thus the exponential factor is bounded below by a positive constant. The Stirling square-root prefactor is Theta_alpha(n^-1/2). There are Theta(sqrt n) values of ell of the required congruence in the window. Adding these disjoint events proves the uniform lower bound mu(d monomer | 0 monomer)>=c_alpha>0 for every central distance.

Therefore Q_ij>=c_alpha/n whenever j-i mod n lies in [n/8,7n/8]. The sets of such intermediates for i and j each occupy three quarters of the circle and intersect in at least n/2-O(1) sites. Hence Q²_ij>=c'_alpha/n for all i,j for large n.

Let S f(i)=E_(mu_i) f be conditional expectation from configurations to anchors, with the uniform anchor measure. Its adjoint is S* g(w)=(1/m) sum_{i monomer in w}g(i). Then SS*=Q, so Q is symmetric positive semidefinite. The minorization Q²>=c' times the uniform projection gives spectral radius <=sqrt(1-c') on centered functions by writing Q²=c' U+(1-c')R with R a reversible stochastic matrix. Nonzero spectra of S*S and SS* coincide. On centered f we obtain
(1/n)sum_i Var_(mu_i) f
 = Var_mu f - ||Sf||²
 >= (1-sqrt(1-c')) Var_mu f.
This avoids any assumption about the dynamics of a tagged physical anchor. It is the key scalar-to-circle variance comparison.

## 3. Average the local Dirichlet bounds
Use the combinatorial Laplacian normalization E(f,f)=1/2 E_mu sum_{neighbors}(f(w')-f(w))². The averaged restricted energies are at most the full energy: an edge with endpoints w,w' is counted only for anchors that are monomers in BOTH words. There are at most m such anchors, and the averaging/conditioning multiplier is (1/n)*(n/m)=1/m. Thus
(1/n)sum_i E_i(f,f) <= E(f,f).
Combine this with both previous variance inequalities to prove Var_mu f<=C_alpha n² E(f,f), the desired lower bound. The matching upper order follows from Erdős's actual monomer Fourier-mode calculation; no lower bound on a tagged particle or artificial compressed cyclic chain is used. The complete graph includes extra long slides, which can only raise its gap; the comparison has already used allowed one-bit moves.

## Three archive directions
- [March transitive translucent permutohedron](https://github.com/eliottcassidy2000/math/commit/47f9435010ef44e921bd735bd9066e08deedac49) identifies adjacency transpositions inside a tournament carrier; the reference exclusion process here is a quotient of exactly that kind of path sorting geometry.
- [Anchored Erdős25 variance criterion](https://github.com/eliottcassidy2000/math/commit/88965feb0a76973fa992174fa78cc48c1c00a056) separates a variance property within an anchor from unrestricted global density; here it motivates the reverse variance comparison via the anchor kernel rather than assuming independent cuts.
- [Hidden Walsh coset conditional variance law](https://github.com/eliottcassidy2000/math/commit/cc78d7331ae55c50a75e0c80622bd0a78b8e37a7) contrasts retaining a conditional slice with ignoring the missing common mode; here SS* proves the missing anchor mode is bounded in norm and therefore the average slice variance controls the full variance.

The three mechanisms are not equivalences to the corresponding archived open problems. No all-alpha sharp constant or impulse-center prize is asserted.
