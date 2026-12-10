# The Frattini quotient controls essential finite Artin descent

December 10, 2026. Combines the [transfer-index criterion](https://github.com/eliottcassidy2000/math/commit/87445be5eb78ef9c1c5c41b3449d48f695a5c630) and [elementary-abelian depth ranks](fermat_absolute_shtuka_dyadic_depth_rank_20261210.md). The result separates a finite Artin class invisible on every proper overlap from a marked comparison that must also see the non-elementary layer. It does not construct analytic Habiro coefficients or an absolute shtuka.

For a finite G and G-lattice M let \(H^1_{\rm ess}(G,M)\) be the kernel of restriction to every proper subgroup. For a nontrivial finite p-group G put \(\Phi=\Phi(G)\) and \(r=\dim_{\mathbb F_p}(G/\Phi)\). Then inflation gives an exact identification
\[
            H^1_{\rm ess}(G/\Phi,M^\Phi)\ \simeq\ H^1_{\rm ess}(G,M).
\]
For a group that is not a p-group for any p the essential group is zero over \(\mathbb Z\); over \(\mathbb Z_\ell\) it is zero if G is not an \(\ell\)-group.

Indeed, adjust an essential cocycle by a coboundary so that it vanishes on \(\Phi\). Computing its value at \(\phi g=g(g^{-1}\phi g)\) in two ways shows that its values are \(\Phi\)-fixed and constant on cosets. If two such cocycles differ by a coboundary on G, that vector is itself \(\Phi\)-fixed. For a proper subgroup of \(G/\Phi\), its preimage is proper and a splitting coboundary vector over that preimage must be \(\Phi\)-fixed. Conversely, every proper subgroup of G has proper image in \(G/\Phi\), since it lies in a maximal subgroup containing \(\Phi\). This proves both directions. For a non-p-group the indices of all Sylow subgroups have gcd one; summing translates of local frames gives global invariant vectors with these indices as augmentations. A linear combination gives augmentation one. Over \(\mathbb Z_\ell\) the single proper Sylow subgroup has unit index and suffices.

In particular a decomposition subgroup projects onto the whole Frattini quotient iff it is the whole G. On a finite Artin cover with all local decomposition groups proper, inflation of an essential Frattini-quotient example gives a global defect invisible at every individual local group. Coherent identifications in a larger geometric coefficient category remain a separate question.

## Sharp ordinary and residual ranks

Let \(0\to M\to E\to\mathbb Z_p\to0\) be split on every proper subgroup; require its class to remain nonzero modulo \(p^b\). The fixed lattice \(E^\Phi\) is saturated, and its augmentation is onto by the local frame on \(\Phi\). Frames for the preimages of proper quotient subgroups lie in \(E^\Phi\). Saturation gives an injection on reductions, so the absence of a global frame in \(E/p^bE\) implies absence in \(E^\Phi/p^bE^\Phi\). The sharp elementary-abelian bounds apply there, and inflation attains them. The exact minimum **kernel** rank is
\[
 \operatorname{rank}M=
 \begin{cases}
 p^r-1,&p\text{ odd or }b\ge2,\\
 2^r+r-2,&p=2,\ b=1.
 \end{cases}
\]
Without a specified depth the minimum nonzero integral rank is \(p^r-1\). For r=1 the computation uses \(\mathbb Z_p[\zeta_p]\), where the generator multiplies by \(\zeta_p\) and the cocycle class of 1 survives every reduction. Any rational nontrivial component for \(C_p\) already needs \(p-1\) dimensions. For \(r\ge2\) use the cited rank theorems.

## Exactly how much it costs to detect the Frattini layer as well

Let \(\mu_\Phi(G)\) be the least dimension of a \(\mathbb Q_p[G]\)-representation faithful on \(\Phi\), with value zero when \(\Phi=1\). Add the requirement that the residual coefficient action on \(E/p^bE\) is faithful on \(\Phi\). For p odd, or p=2 and \(b\ge2\), the exact minimum **total** rank is
\[
                    \operatorname{rank}E=p^r+\mu_\Phi(G).
\]
For the lower bound, split \(E_{\mathbb Q_p}^{\Phi}\) off rationally by averaging over the normal subgroup. Its saturated fixed lattice already has rank at least \(p^r\) from the coarse obstruction. The rational complement must be faithful on \(\Phi\), as an element acting identically on it would act identically on all of E. This argument does not assume an integral decomposition.

For sharpness add a stable lattice in a minimal rational detector to the inflated rank-\(p^r\) essential extension, with zero augmentation on the added factor. The direct sum cannot supply a new global frame. The detector remains faithful on \(\Phi\) after reduction: a nonidentity matrix of finite p-power order cannot be congruent to \(I\) modulo p if p is odd, or modulo 4 if p=2. In fact if \(A=I+p^aB\) with some unit entry of B, then the binomial expansion gives \(v_p(A^p-I)=a+1\) in these two ranges, and iteration excludes torsion. This explains why the first dyadic reduction may require integral glue instead, as in the [extraspecial examples](https://github.com/eliottcassidy2000/math/commit/531133aecb7e573ba60da0af415ced393c6be8aa).

For abelian \(G=\prod_{i=1}^r C_{p^{e_i}}\) the detector cost is explicit:
\[
                  \mu_\Phi(G)=\sum_{e_i\ge2}p^{e_i-1}(p-1).
\]
The coordinate characters of the factors with \(e_i\ge2\) attain it. For the lower bound, rational irreducibles corresponding to characters of order \(p^a\) each cost \(\varphi(p^a)\) dimensions. Within the order-p subgroup of \(\Phi=pG\), the top elements of factors with \(e_i\ge a\) span a subspace of dimension equal to their number. Characters of order smaller than \(p^a\) vanish on it. Faithfulness therefore requires at least that many character orbits of order at least \(p^a\); conjugates of one orbit impose just one independent linear constraint there. Comparing cumulative counts for every \(a\ge2\) gives the sum. For example \(C_{p^m}\) for \(m\ge2\) costs \(p+p^{m-1}(p-1)\) in the joint test, even though the ordinary essential defect alone needs only total rank p.

This quantifies exactly which information the proper-overlap comparisons forget: the elementary generator quotient suffices for an essential defect, while the Frattini layer must be paid for separately if a marked coefficient test demands it.
