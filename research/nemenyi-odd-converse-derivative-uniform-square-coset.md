# Odd self-converse spectrum: derivative is the paired even characteristic polynomial

Standalone pure graph mathematics pass 000089 (manifest constant-depth PKE, source methods excluded). Extends the even/odd spectral dictionary beyond nilpotence.

Take an odd self-converse tournament with a named converse involution fixing the middle vertex, and let A_e be the even tournament obtained by deleting that vertex. Then over F2
  χ_odd'(λ)=χ_even(λ).
Indeed the derivative of a characteristic polynomial is the sum of all principal-deletion polynomials. Deleting either endpoint of a reversal pair gives mutually converse subtournaments, hence equal characteristic polynomials, which cancel in characteristic two. Only the fixed center deletion survives. This is an identity for EVERY odd self-converse tournament. In even order the same argument gives χ_even'=0 and hence the square law.

Now fix a squarefree-characteristic symmetric shadow K of the even board A_e. Let s(λ)=√χ_even(λ), a binary monic degree-k polynomial. As the edges of the additional fixed middle vertex vary independently subject to converse (2^k choices), the characteristic polynomial of the odd tournament runs bijectively and uniformly through
  χ_0(λ)+g(λ)^2, deg g<k,
where χ_0 is any one base choice. Equivalently every monic degree-(2k+1) polynomial of trace zero with the prescribed derivative s² occurs exactly once. Thus the odd insertion is a literal square-polynomial register aligned with the even derivative, not merely a relation of counts.

## Proof of uniformity
In the paired-coordinate bordered symmetric chart, let G(z)=det(zI+K), F(z)=det(zI+K') with
 K'=[[K,h],[h^t,k mod2]], h varying over all F2^k.
Rank-one/border determinant gives F(z)=(z+k)G(z)+H_h(z), with H_h=h^t adj(zI+K)h. Because the adjugate is symmetric over F2 and h binary, H_h is linear in h with degree≤k−1. If K has squarefree spectrum, over the algebraic closure its distinct eigenvectors form a perpendicular nondegenerate basis. At each eigenvalue α, the adjugate has rank one proportional to the eigenvector outer product. Hence H_h identically zero forces all eigenvector pairings with h zero, and h=0. The linear map is therefore bijective onto all binary polynomials H of degree<k. In the earlier formula χ_odd=F+zG+λ(F'+zG'), varying H adds H(λ²+λ)+λ H'(λ²+λ), which equals g(λ)² by the even square-root bijection. This proves the claimed affine square coset, also visible directly from the derivative identity and fixed degree/trace leading terms.

## Exact repeated-factor law for the odd extension
Factor s=∏_P P^e, q_P=2^deg P. For independent uniform g degree<k, the CRT residues g mod P^e are mutually independent uniform. Every irreducible P outside s occurs in χ_odd only simply, since its derivative is s². For P within s, χ_0 mod P^(2e) is a square: in characteristic two derivative vanishes modulo P^(2e), and the square subspace of the truncated ring is exactly its derivative-zero subspace. One direct proof is to write χ_0=A(λ)^2+λ B(λ)^2; derivative B² divisible by P^(2e) so modulo this power only A² remains. Thus for j≤e,
 Pr(P^(2j)|χ_odd)=Pr(g+A≡0 mod P^j)=q_P^(−j).
Before the saturation valuation2e, all valuations are even. The truncated random variables min(floor(v_P(χ_odd)/2),e) are independent geometric tails. On the final saturated event the valuation can be 2e or 2e+1 (since the derivative has valuation exactly2e), a finer last digit not claimed independent here.

In particular the probability the ODD characteristic polynomial is squarefree, conditional on the fixed even K and its squarefree spectrum hypothesis, is EXACTLY
  ∏_{P|s}(1−2^(-deg P)).
This is a count of squarefree odd spectra, sufficient for cyclic adjacency; we do not claim it counts all cyclic odd adjacencies. It is an explicit factorization-dependent extension law relating consecutive tournament sizes.

## Structural meaning and checks
The first derivative of a tournament characteristic polynomial is normally a sum over all n deletions; in the reflected odd case all but ONE deletion cancels, leaving the actual paired even tournament. This is the discrete analogue of the user's staircase idea of removing the central diagonal. Exhaustive labeled shadow-borders at k≤4 for every compatible squarefree symmetric K (209 such K) showed that all 2^k characteristic polynomials are distinct, proving no finite alias in the uniform insertion claim. The separate finite spectral formulas were already checked for all fixed-R boards through seven vertices.

Three archive roots: Gilbreath's leading-wall deletion versus full Pascal derivative, the A000568 consecutive-size metagraph node deletion, and the prime-power ramified valuation tail with a final unresolved carry digit. The new result merges them in an actual characteristic-polynomial identity with independent CRT multiplicity lanes. Nothing here establishes Collatz or a general tournament isomorphism count.

Prior spectral formula https://github.com/eliottcassidy2000/math/commit/b78f6a8b8df32e136e7aae870cff9da3e5f00474 .
