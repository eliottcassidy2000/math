# At the delayed prime 3511 the sign-preserving optimum has a closed form

[Euler's finite transfer](https://github.com/eliottcassidy2000/abstract-structures/commit/cad51cafa49407cd1ea4b5223039965e245ba425) computes sign-preserving Schur packing on a prime-power tower when the doubling order grows late. At the index-two, delay-two prime 3511 there is a direct construction for **all** depths. Contrast [immediate growth at 7 and 23](https://github.com/eliottcassidy2000/abstract-structures/commit/44a160e41d13a37813ea0489c89c1679c626ae03), where no nonempty sign-preserving packing exists.

Let p be an odd prime with odd ord_p(2)=(p−1)/2 and delay v_p(2^ord_p(2)−1)=2. At depth t the number of sign classes (pairs of opposite doubling orbits) is V_t=1+p(t−1). Then the exact number of ordinary Schur triples achievable while preserving negation is
  2 floor(V_t/3).
Moreover, at p=3511 the exact unrestricted Schur count is floor(2V_t/3) at every depth, not only sufficiently large depth. Thus preserving the sign there costs exactly one triple when t≡2 mod 3 and costs nothing otherwise.

## Sign tags turn a stable level into an arithmetic-progression bank

Within an additive-order level p^u, u≥2, use the unit parameter. Its quotient by ±⟨2⟩ reduces bijectively to that modulo p². There ±⟨2⟩ is the subgroup of order p−1, and every sign class has a tag x∈F_p represented by 1+px. The level u=1 has just one sign class, and every sign class at any level projects onto all nonzero residues mod p after allowing the sign and doubling as choices of representatives.

Three distinct tags in arithmetic progression form a sign-Schur triple: (1+px)+(1+py)=2(1+p(x+y)/2) in the unit parameter, and 2 does not change the sign class. Thus in any prescribed affine order of the F_p tags one can leave a block of r tags and pack all the other tags whenever p−r is divisible by three, by using consecutive groups of three. A sign triple here means a relation among three distinct sign classes; it lifts to the relation and its negative, using six distinct ordinary orbit classes.

## One lower sign class can use *any* two distinct upper tags

For adjacent heights u−1,u (u≥2), take an arbitrary lower sign class W and two different upper tags x,y. Choose its representative W_mod with W_mod≡x−y mod p. This choice is always available by surjectivity on residues of the lower sign class. In the upper unit parameter the embedded lower term is pW_mod. Choose A lifting 1+px at the upper height, and set B=pW_mod−A. Then B≡−(1+py) mod p², so B has the upper sign tag y. The relation A+B=pW_mod joins exactly those two upper sign classes to the prescribed lower class, and its negative uses the other lifts. This works at the first stable layer and every later layer. A deeper gap would force x=y and lose the sign-preserving move, as in the transfer theorem.

## Exact queue, and the final unpaired triple at 3511

Start with one unmatched sign class at height 1. If r≤2 sign classes arrive unmatched from the previous level, reserve 2r+q tags upstairs, with q∈{0,1,2} chosen so q≡p+r mod3. At most six tags are needed (the primes in the hypothesis have p≥7). Pack the rest by consecutive arithmetic progressions. Use 2r of the reserves in pairs to absorb the r lower classes, leaving only q. Iterating gives exactly V_t mod3 leftover sign classes, hence meets the upper bound floor(V_t/3) for the sign quotient.

For p=3511 one checks by modular exponentiation that 2^1755=1+p²·1781 mod p³, while 2^585,2^351,2^135 give 756,1578,88 mod p, respectively. Thus the hypothesized order and delay hold. Also 3^(p−1)≡1+7p mod p², so −3 has nonzero principal-unit tag τ (indeed τ=−7 mod p). When V_t≡2 mod3, the last level is stable and we may leave the two unused sign tags x,x+τ: choose the affine order of that level with step τ, with the desired two as part of the reserved block, and use every other reserved tag for lower absorption. Now take an actual unit A of tag x. The literal Schur relation
  A + (−4A) = −3A
uses the two **opposite** ordinary orbit classes over x (because 4 is a doubling power), and one ordinary orbit over x+τ. These are three distinct unused orbits. This single unpaired triple closes the one-triple gap to floor(2V_t/3). For the other residues of V_t the invariant construction is already as large as the unrestricted bound. At p=3511, V_t≡t mod3. The final argument also works for any prime with the same index/delay hypotheses and nonzero Fermat quotient for 3.

Thus 3511 has exact cap-three/cap-four reflection-clock deficit ceil(V_t/3) at every terminal gcd p^t, by the [short-hop orbit upper bound](https://github.com/eliottcassidy2000/math/commit/5813ae3adf3ccc94f16ac886cf287054caeb969f). The sign-equivariant theorem is about invariant Schur packings; it does not separately impose a symmetry rule on the route-level vote packing.

Independent archive draws: [norm-stable cyclotomic cuffs](https://github.com/eliottcassidy2000/math/commit/b949c63bde59b58d2b6a62723e9ccc795b35acae) motivate reading the principal unit rather than only the norm/Teichmüller part; [correlated principal-unit clocks](https://github.com/eliottcassidy2000/math/commit/84a0d417101f86ffe255b3eb5256b4657eeb233f) motivate treating the adjacent correction as a specific unit displacement; [odd multiplier orbits and antipodal sign lifts](https://github.com/eliottcassidy2000/math/commit/2b7b56fa507aba904b7d327dd79b6f00672e8181) motivate separating an invariant pair of triples from the one final unpaired move. No claim is made about the frequency of delayed primes.
