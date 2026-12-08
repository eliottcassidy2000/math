# The golden quintic compiler for odd cycles

The pentagon was not special at the transfer-matrix layer. Its special feature is that the **primitive signed trace has degree two**, so the five-step return has a golden quadratic hidden inside it. This extends the [golden quintic/Moore ledger](../golden_quintic_moore_simplex_dimensions_20261207/README.md), the [base‑11 signed trace clock](../base11_fifth_golden_projective_105_20261208/README.md), the prior [Fermat chord-energy chart](https://github.com/eliottcassidy2000/math/commit/5ec1816de0ff82c54fa9b5dd8b75f3d0f7e08b3e), and the [recursive clock dictionary](../recursive_modular_clock_dictionary_20261208/README.md).

## 1. Four equivalent constructions at every odd length

Let T(x)=[[x,−1],[1,0]] and D_n(x)=tr(T(x)^n). The [Dickson trace identity](https://arxiv.org/abs/1707.06877) gives
\[
D_0=2,\quad D_1=x,\quad D_{n+1}=xD_n-D_{n-1},
\qquad D_n(u+u^{-1})=u^n+u^{-n}.
\]
The pentagon writes D_5=x^5−5x³+5x; the triangle writes D_3=x³−3x, the heptagon D_7=x^7−7x^5+14x³−7x. These constructions give the same polynomial:
1. **Transfer:** propagate the determinant-one two-state matrix for n steps, then take its trace.
2. **Circle spectrum:** for the usual cycle adjacency, det(xI−A(C_n))=D_n(x)−2. If one undirected edge has weight −1, use signed adjacency A^− and obtain det(xI−A^−)=D_n(x)+2. This follows by Fourier modes with boundary u^n=+1 or −1. Moving the minus sign to another edge by a diagonal sign change does not alter the spectrum.
3. **Matchings:** D_n is the signed monomer-dimer polynomial of the n-cycle. In the determinant expansion a selected disjoint transposition contributes −1, an unused site contributes x, and the only remaining terms are the two directed traversals of the whole cycle. For unsigned adjacency those terms sum to −2; for a negative seam they sum to +2. Thus D_n's coefficient of x^(n−2j) is (−1)^j n/(n−j) binomial(n−j,j).
4. **Tournament label clock:** label the regular carousel on Z/n by its cyclic order. Its rotation is an actual automorphism. On the first real Fourier plane of the *label-rotation operator*, its trace is 2 cos(2pi/n). For odd n, negating the permutation matrix is diagonally conjugate to a shift with one minus seam, giving angle traces (2k+1)pi/n; choose the plane for pi/n to recover the primitive signed trace. This is a reading on a marked tournament action, **not** on the tournament's adjacency matrix or its Hamiltonian paths.

The recursion in length is D_(ab)=D_a∘D_b. Thus a composite-length trace factors as a composition of return operations. A prime-length D_p is indecomposable as a polynomial of nontrivial degrees, even if the primitive trace itself can be constructed by square roots.

## 2. What equals the golden quadratic?

Define P_d(x) as the monic real cyclotomic polynomial of ζ_d+ζ_d^(-1), and G_d(x) as the monic real cyclotomic polynomial of the signed primitive address 2 cos(pi/d), for odd d>1. Thus G_d(x)=(-1)^(phi(d)/2)P_d(-x), since primitive 2d-th roots are negatives of primitive d-th roots. Then
\[
D_n(x)-2=(x-2)\prod_{\substack{d\mid n\\d>1}}P_d(x)^2,\qquad
D_n(x)+2=(x+2)\prod_{\substack{d\mid n\\d>1}}G_d(x)^2 .
\]
For the plus sign, choose u^n=−1. The root u=−1 projects to x=−2 once; the rest come in inverse pairs at each possible exact signed order 2d. These are all the n eigenmodes of the signed cycle, giving the stated multiplicities. This determines the primitive factor recursively. In particular at odd prime p, P_p=1+sum_{j=1}^{(p−1)/2} D_j.

| n | Primitive signed trace polynomial G_n | What is new |
|---:|---|---|
| 3 | x−1 | rational trace |
| 5 | x²−x−1 | golden conjugates |
| 7 | x³−x²−2x+1 | one unavoidable cubic field |
| 9 | x³−3x−1 | a primitive 9-layer in addition to the old triangle |
| 15 | x⁴+x³−4x²−4x+1 | the relative phase of the 3- and 5-clocks |
| 17 | x⁸−x⁷−7x⁶+6x⁵+15x⁴−10x³−10x²+4x+1 | a tower of three quadratic trace extensions |

Thus the golden formula is exactly D_5+2=(x+2)(x²−x−1)^2. For 9, D_9+2=(x+2)(x−1)^2(x³−3x−1)^2, making the old-return versus new-return distinction visible. A trace reading alone does not remember which direction a polygon turns; the two primitive modes u and u^(-1) have the same trace, just as in the base-11 reversal example.

## 3. Fermat lengths split by square roots, not by shorter returns

The signed primitive real trace field of a prime p has Galois group F_p^*/{±1}, cyclic of order (p−1)/2. It is a tower of quadratics exactly when p−1 is a power of two. If 2^a+1 is prime, a itself must be a power of two, since an odd factor of a gives a difference-of-powers factorization. Conversely this cyclic 2-group has a unique subgroup tower of each index, yielding the quadratic construction.

There is a concrete recursive Gaussian-period algorithm for a Fermat prime p. Pick a primitive root g and put m=(p−1)/2. At level i keep the sums of ζ_p^(g^k)+ζ_p^(-g^k) over k in each congruence class mod 2^i within Z/m. Splitting a class in half makes two new periods. Their sum is the parent period and their product is fixed over the previous layer, so they are the roots of one quadratic at that step. Repeat until each class is a singleton. For 3,5,17,257,65537 the real trace degrees are 1,2,8,128,32768: respectively 0,1,3,7,15 successive quadratic layers. At 17 this is a constructive analogue of the golden conjugate pair, but D_17 has no smaller nontrivial polynomial return factors. The claim applies to any Fermat prime; it does not exclude another. For the difference between the trace field and the straightedge-and-compass statement see [Gauss and the cyclotomic construction](https://hrj.episciences.org/8925/pdf).

Composite odd lengths can glue their relative phase rather than start from scratch. For coprime odd a,b>1 take primitive phase variables u,v of orders a,b, and let x=u+u^(-1), y=v+v^(-1). Then the two ways to glue the forgotten signs are w=uv+(uv)^(-1) and w'=u/v+v/u. They solve
\[
z^2-xy z+x^2+y^2-4=0,\qquad
\Delta=(x^2-4)(y^2-4).
\]
Negate the results for the primitive signed chart of length ab. The two outcomes are distinct because neither u nor v is its own inverse. For r coprime odd factors there are exactly 2^(r−1) relative sign choices, by CRT: only the common inversion is quotiented. Thus 15 genuinely needs a new phase choice beyond the triangle and pentagon, but that extra choice is quadratic. This also explains why gluing constructible Fermat polygons does not itself create an odd-degree obstruction. In tournament language one scalar per block forgets the very comparison needed to glue the blocks.

## 4. Finite prime clocks and ghost returns

For an odd prime q not dividing n, Frobenius on a primitive signed trace is u+u^(-1)→u^q+u^(-q). Therefore every irreducible factor of G_n over F_q has degree the least k>=1 with q^k≡±1 mod n (odd powers are understood modulo 2n equivalently). At prime length p the primitive signed trace is readable over F_q exactly when q≡±1 mod p, and all (p−1)/2 distinct primitive traces then occur. So for 17, readability in the base field and a quadratic tower over Q are different tests.

At the **length prime itself**, trace and matrix return diverge sharply. Let p>=5 be prime and n=p^a. For each j>=1 the relation between Phi_(2p^j)(u) and G_(p^j)(u+u^(-1)) shows
\[
G_{p^j}(x)\equiv (x+2)^{\phi(p^j)/2}\pmod p,\qquad
G_{p^j}(-2)=\pm p .
\]
Indeed Phi_(2p^j)(u) reduces to (u+1)^phi, and (u+1)^2/u=x+2. The displayed degree is at least two, hence for integer x=−2 mod p all nonconstant terms in the expansion about −2 vanish mod p². The valuation of every G_(p^j)(x) is exactly one. Thus each primitive factor has its lone root mod p but no root mod p², while the **whole trace equation** has the exact carry
\[
v_p(D_{p^a}(x)+2)=v_p(x+2)+2a\quad (x\equiv-2\bmod p).
\]
If x is not −2 mod p there is no return even mod p. For p=3 the first primitive trace is linear so the corresponding no-lift assertion fails, as it should.

In particular at prime length p, every x≡−2 mod p gives trace return modulo p³, yet **no such companion matrix has T(x)^p=−I mod p²**. The lower-left entry is V_(p−1)(x), where V_j(u+u^(-1))=(u^(j+1)−u^(-j−1))/(u−u^(-1)). Mod p its polynomial is (x²−4)^((p−1)/2), by the characteristic-p binomial identity. At −2 its exact value is p. Since the multiplicity at −2 mod p is at least two, its value at any integer x≡−2 mod p is p mod p², not zero. This is an explicit whole family of ghost returns on the scalar trace axis. The earlier level-11 example in which an eigenvalue returns while a unipotent component keeps moving is the same information loss under a different matrix origin.

Replay: node verify.cjs. The script recursively computes the signed primitive polynomials, checks the factorization in several prime, prime-power, and composite cases, and exercises the ramified valuation formula. No new tournament-spectrum or Fermat-primality claim is made.
