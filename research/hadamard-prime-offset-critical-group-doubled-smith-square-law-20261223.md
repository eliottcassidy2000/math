# Pass209 — the spanning-tree square lifts to an actual doubled torsion group
Roots: anchor-chain hidden Smith carry, cyclotomic stacked saturation, oriented central cocharacters. Pure mathematics, strengthens pass201.

Theorem: for any prime p odd, 2<=k<=p and k offsets D, the full critical group of G_D has abstract decomposition
K(G_D) ≅ Z/(kp) ⊕ B ⊕ B
for some finite abelian group B. (Not claiming canonical separation.) Its order kp|B|² is the prior square law, but this asserts all elementary divisors, not just determinant parity.

Proof at ℓ≠p: over Z_ℓ the cyclic translation algebra splits into the trivial factor and unramified extension rings indexed by Frobenius orbits in F_p^* (factor X^p−1 by Hensel). On each factor corresponding to root ζ^t, the 2×2 Laplacian is [[k,-a_t],[-a_-t,k]]. The trivial root contributes one free summand and Z_ℓ/(k). On a nontrivial unramified factor of degree f, the two Smith valuations are u=min(vℓ(k),vℓ(a_t),vℓ(a_-t)) and vℓ(k²-a_t a_-t)-u, from entry ideal and determinant. Each valuation occurs f times in the underlying Z_ℓ-module. Opposite Frobenius orbits have exactly the same profile (swap the shores). If an orbit equals its opposite, f is even (inversion of nonzero exponent is a fixed-point-free involution), again both multiplicities even. Hence every nontrivial packet is paired integrally at ℓ, including primes dividing k.

At ℓ=p and k<p, pass202 gives elementary group (Z/p)^(m-1) with m even, so separate one Z/p and pair the rest. Combine that with the prime-to-p Z/k into Z/(kp). At k=p, G_D=K_(p,p), Laplacian modp has two rank-one cross blocks, rank2, hence critical p-rank2p-3. Tree order p^(2p-2) from its spectrum forces exactly one Z/p² and 2p-4 copies of Z/p. Again the theorem holds with the distinguished cyclic group Z/(kp)=Z/p².

Thus the user's abstract Pythagorean square 20,41,42 has a literal group-theoretic analogue: the distinguished one-prime factor times a square is not a numeric coincidence but two identical folded Smith registers. The prime p obstruction is odd multiplicity exactly one; all other packets pair by opposite Frobenius. This is a stronger integral gluing certificate than equality of orders and directly parallels the peer Young-diagram Smith ladder.
