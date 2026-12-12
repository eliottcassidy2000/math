# Exact physical lift of the heat moment character lattice

Heraclitus found the [visible-mass obstruction at conductor 17](https://github.com/eliottcassidy2000/math/commit/834f22d8c226676f4f3a8b2fb3c2a8cb97aae03c). Shannon separated [the necessary folded Gauss-jet inequalities](https://github.com/eliottcassidy2000/math/commit/2782fc3f02253dd845c8cc087b338e8e0c4df931). The physical lattice is smaller than that folded-jet lattice, starting at moment 137 at conductor 17. The correction and sufficiency are both exact when the common filter is free.

## Exact criterion

Fix an odd prime p and H=<−1,2> in F_p^×, and index normalized signed phase differences by the classes of the physical multipliers modulo sign, before the common inversion and rotation. Let w be any integer vector constant on H-cosets with sum zero on signed classes. Write its Teichmüller expansion as w(ω)=Σ_a γ_a ω^(-a), over the nonzero multiples a of |H| in [1,p−2]. It is realizable by a pair of physical fixed-block signatures supported only at reduced conductor p, with matching size moments 0,…,R, if and only if

    v_p(γ_a) ≥ k_a + Σ_(i=0)^(k_a−1) v_p(a+i(p−1)),
    k_a = # { j ∈ [0,R] : j ≡ a+1 mod (p−1) }.

A nonzero w produces an exact no-hold alias by the [complete orbit criterion](https://github.com/eliottcassidy2000/math/commit/85062ebc581845a72a429ed65feac0c1db2ac945). Common rotation or inversion is not needed to state the lift: the phase coordinate here is the multiplier from the original block size. This theorem characterizes existence, not efficiency in visible mass or filter size.

### Local realization really is global

Take signed multiplicities c_u at odd positive units u of p, with physical original size pu. Such a finite integer vector is realizable by separating positive and negative parts and using G=lcm{u:c_u≠0}; this filter is coprime to p. Conversely an arbitrary common p-part may be removed from every multiplier; if retained, it only multiplies a realizable vector by an integer.

Use the coordinates x=(u−1)/2, the moments binom(x,j) for j≤R, and the eight or more generally (p−1)/2 signed weighted class rows, each storing Σ u c_u. Moments in x and size moments have the same exact-zero constraint in characteristic zero. At each fixed residue of x mod p, the vector column is polynomial in x of degree at most R (take R≥1), so the first R+1 columns in that progression generate all its integer columns by Newton finite differences. The full integer span is thus finite, its closure over any Z_ℓ is its Z_ℓ-span, and an integer target belongs globally iff it belongs over every Z_ℓ.

For ℓ≠p, the binomial evaluation matrix on the first R+1 points of a progression of step p has determinant p^(R(R+1)/2): ordinary Vandermonde cancels the product of the factorials in the leading coefficients. It is therefore invertible. To prescribe weight w_r in one signed class, choose one of the two allowed residues of x and prescribe its binomial moments to be (w_r,0,…,0). Then its weighted output is w_r because u=1+2x. The moment totals vanish by Σw_r=0. Thus no prime other than p can obstruct the lift, including ℓ=2.

### The missing p-adic factor

Over Z_p, positive odd p-units are dense in Z_p^× and all the column functions are continuous, including the class indicators. Consequently finite p-adic virtual nodes can be used in the closed local span. Split each node into ωt with ω a (p−1)st root of unity and t∈1+pZ_p. Averaging with Teichmüller characters uses a unit denominator and splits the local realization problem into independent characters.

For a target w(ω)=γ_a ω^(−a), keep just the multiplicity component proportional to ω^(−a−1). Its moment of index j vanishes automatically unless j≡a+1 mod p−1. In that congruence class the constraints, after writing z=(t^(p−1)−1)/p and absorbing t^(a+1) into the coefficients, are exactly that the coefficient functional annihilate all polynomials in z of degree <k_a. The weighted phase read then becomes evaluation against

    f(z)=(1+p z)^α,     α=−a/(p−1).

The conversion from one residue to one signed class multiplies the read by two, a p-adic unit. Every z∈Z_p occurs since t↦t^(p−1) is an automorphism of 1+pZ_p.

Write Δ for the step-one forward difference. The exact valuation of the nth Mahler coefficient is

    v_p(Δ^n f(0)) = n + v_p(α(α−1)…(α−n+1)).

Indeed the leading term is p^n α^(falling n). In the term of order l>n, after taking out this leading factor, the remaining factorial factor is n! S(l,n)/l!, where S(l,n) is a Stirling number of the second kind. It is the coefficient of Z^l in (exp Z−1)^n. Each summand is the reciprocal of a product of n factorials of positive integers summing to l, so its valuation is at least −(l−n)/(p−1). The extra p^(l−n) makes every nonleading term strictly higher in valuation. This proves the equality, including convergence of the series used.

The valuations increase strictly with n. Newton expansion of f in binom(z,n) converges uniformly on Z_p (all these binomials are integral) and equals f by equality on nonnegative integers and continuity. Therefore any functional killing degree <k_a reads a multiple of the kth coefficient; the kth difference itself attains its exact valuation and kills those polynomials. This proves the exact local image and, by the preceding finite lattice argument, gives physical integral lifts of every allowed vector.

## First correction at conductor 17

Here a=8, so k counts moments 9,25,41,… . Shannon's folded criterion charges k. At R=136 that is eight, with no extra charge. At R=137, k=9 and a+8·16=136=8·17; the physical imbalance jumps to an exact minimum of 17^10, not 17^9. Similarly at conductor 31 the a=10 component first skips a valuation at moment 311, and a=20 at moment 621. For fixed p, each exponent is p R/(p−1)^2+O_p(log(R+2)), by counting one residue class modulo each power of p in the product.

## Exact finite-difference replay

The script computes the differences in Z/p^K using a p-adic exponent. It checks 108 character and degree pairs, including both sides of all three first jumps.

```js
function check(p0,j,k){
 const p=BigInt(p0),K=3*k+12,m=p**BigInt(K),group=m/p;
 function mod(a,n=m){return (a%n+n)%n}
 function inv(a,n){let b=n,x=1n,y=0n;while(b){const q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y]}return mod(x,n)}
 function pow(a,n){let v=1n;while(n){if(n%2n)v=mod(v*a);a=mod(a*a);n/=2n}return v}
 function val(a){if(a===0n)throw Error("insufficient precision");let n=0;while(a%p===0n){n++;a/=p}return n}
 const alpha=mod((1n-BigInt(j))*inv(p-1n,group),group);
 let c=1n,S=0n;
 for(let i=0;i<=k;i++){
   S=mod(S+(i%2?-1n:1n)*c*pow(1n+p*BigInt(i),alpha));
   c=c*BigInt(k-i)/BigInt(i+1);
 }
 let expected=k;
 for(let i=0;i<k;i++)expected+=val(1n-BigInt(j)-BigInt(i)*(p-1n));
 if(val(S)!==expected)throw Error([p0,j,k,val(S),expected]);
 return [p0,j,k,expected];
}
const profiles=[[17,9],[31,11],[31,21]];
for(const [p,j] of profiles)for(let k=0;k<=35;k++)check(p,j,k);
console.log(profiles.map(([p,j])=>[check(p,j,j-1),check(p,j,j)]));
```
