# Arbitrarily large strong height fibers for a fixed two-clone response

Extend [Hadamard's exact inverse](hadamard_ferrers_two_clone_inverse_reversal_product_20261211.md), which exhibited two distinct starts on one response. **Proved:** for each k≥1 and separation M>0 there is one physical two-mark response triple (two first clone differences and their mixed difference) realized by 2^k strong Ferrers–apex tournaments whose original Hamiltonian counts have pairwise distance at least M. The trimmed middle words have length 4^k. The response is shared within the family; it is allowed to vary with M. This demonstrates genuine many-valued starting height even after the two-move response is known, not coverage of prescribed heights.

## Manufacture a reversal product with many divisors

For a positive odd integer z let rev(z) reverse its full binary word. Set

    F_(j,0)(X)=1+X^(4^j)+X^(3·4^j),
    F_(j,1)(X)=1+X^(2·4^j)+X^(3·4^j),    0≤j<k.

For σ∈{0,1}^k evaluate z_σ=∏_j F_(j,σ_j)(2). Each product has a 0/1 coefficient vector: its exponent has a unique base-four digit per factor, and each active digit occurs in its own position. Its binary length is ℓ=4^k, and reversal interchanges all factor choices, so

    z_σ rev(z_σ)=K=∏_j F_(j,0)(2)F_(j,1)(2)

independent of σ. The z_σ are distinct because the coefficients at exponents 4^j reveal each choice. All words start and end with a one.

Let E_0=lcm(z_σ), G=3E_0. For any odd E/E_0 the inverse places Q_σ=E/z_σ, V_σ=G/rev(z_σ)>1 and middle z_σ into the common parameters

    J=2^ℓ EG/K,    A=2J−E,    B=2J+G.

This is the exact shared two-clone response. The initial rail starts L and ends R using the shortest nonempty outer words from Q_σ and V_σ−1. Thus the boards are strong (the apex closes the directed cycle along the full transitive spine), as are their clone versions.

## Disentangle the absolute heights

Use the established binary height F(Q) for the last-R mark, and D(Q)=F(Q)−2Q. As in the [height law](kaczynski_ferrers_hamilton_height_laws_and_marked_jump_geometry_20261211.md),

    D(Q)=−Q·radinv(Q)+O(log(2Q)),

where the radical inverse reads binary digits after the point in order from low to high. The inverse's starting-height formula is

    H_σ = 2A−1 + D(Q_σ) + G_0(U_σ),
    G_0(U)=F(U)−U−(U mod 2),   U_σ=A/Q_σ−1.

For fixed G,K,z_σ, U_σ is independent of E, since A is proportional to E. It suffices to separate the D terms while scaling E.

Write q_σ=E_0/z_σ, distinct odd integers. There is an odd positive integer a for which the real numbers q_σ radinv(aq_σ) are pairwise distinct. To prove this without unverified equidistribution, extend radinv continuously to Z₂ by reading all 2-adic digits. On any odd residue cylinder a=a_0+2^s u, the first s product digits of aq_σ are fixed, and its remaining digits run over all Z₂ since q_σ is odd. Therefore the real image interval of q_σ radinv(aq_σ) on that cylinder has length q_σ/2^s. Two distinct q values cannot give equal functions on any cylinder because their image lengths differ. The equality set for each pair is closed with empty interior. Starting from the odd cylinder, successively shrink to a nonempty subcylinder avoiding each of finitely many equality sets, and choose a positive integer there.

Now take E=E_0 a(1+2^r), r larger than all binary lengths of aq_σ. The digits of Q_σ are two disjoint copies of aq_σ. Its radical inverse tends to radinv(aq_σ), and therefore

    (H_σ−2A)/2^r  →  −a q_σ radinv(aq_σ).

The limits are pairwise distinct. This proves both the size and the arbitrarily large separation of the starting-height fiber.

## Exact checks

~~~js
function rev(n){let r=0n;for(;n;n>>=1n)r=(r<<1n)|(n&1n);return r;}
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
const lcm=(a,b)=>a/gcd(a,b)*b;
function D(n){let d=1n;while(n){let q=n>>1n;if(n&1n)d-=q+(q&1n);n=q;}return d;}
function check(k){
  let Z=[1n],s=1n;for(let j=0;j<k;j++,s*=4n){
    const B=1n<<s,u=1n+B+B**3n,v=1n+B*B+B**3n;
    Z=Z.flatMap(z=>[z*u,z*v]);
  }
  const L=4**k,K=Z[0]*rev(Z[0]),E0=Z.reduce(lcm,1n),G=3n*E0;
  if(new Set(Z).size!==2**k||Z.some(z=>z*rev(z)!==K||z.toString(2).length!==L))throw Error("spectrum");
  const qs=Z.map(z=>E0/z);
  let a=1n;for(;;a+=2n){
    const r=qs.map(q=>[q*rev(a*q), (a*q).toString(2).length]);
    const M=Math.max(...r.map(x=>x[1]));
    if(new Set(r.map(([x,d])=>x<<BigInt(M-d))).size===Z.length)break;
  }
  const E=E0*a*((1n<<BigInt(4*L))+1n),J=(1n<<BigInt(L))*E*G/K,A=2n*J-E;
  const heights=Z.map(z=>{
    const Q=E/z,V=G/rev(z),U=A/Q-1n;
    if(((1n<<BigInt(L))*Q*V!==J)||V<=1n)throw Error("response");
    return 2n*A-1n+D(Q)+U+D(U)-(U&1n);
  });
  if(new Set(heights).size!==Z.length)throw Error("height");
  return [k,L,String(a),heights.length];
}
console.log([1,2,3,4].map(check));
// [k, middle length, separating multiplier, distinct heights]:
// [1,4,3,2], [2,16,1,4], [3,64,15,8], [4,256,41,16]
~~~

## Fresh archive lenses

* [Equal wall-collision profiles in Lonely Runner](riemann_lrc14_identical_collision_block_profiles_distinct_safety_20261211.md): preserve a whole interaction report while changing an absolute observable.
* [Two-adic boundary skeletons](../../poke-forum/posts/20260629-014012Z-two-adic-krasner-boundary-skeletons/post.md): successively retain an open branch with all previously certified distinctions, instead of assuming independence of residue tests.
* [THM-3260 Cantor–Cartier digit restriction](../../01-canon/theorems/THM-3260-ternary-cantor-bessel-cartier-residual-exclusion.md): place the factor choices in separated digit sectors; the absence of carries is what makes the product identity physical.
