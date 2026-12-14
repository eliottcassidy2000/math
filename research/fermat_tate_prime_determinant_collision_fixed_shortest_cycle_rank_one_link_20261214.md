# Arbitrarily many rank-two Tate collisions with prime determinant and one shortest-cycle mark

The [theta genus collision](https://github.com/eliottcassidy2000/math/commit/82debb16fda4451d3706f4f1e490df133dca1a71) can disguise the shortest cycle. The [two-coordinate collision](https://github.com/eliottcassidy2000/math/commit/4e4b5905425e7f0766df9061f80d296b5416e32f) can even disguise the underlying surface. The construction here combines both with a **common, unique shortest cycle up to sign, prime valuation determinant, and a rank-one unit coordinate**. It also survives any number of linked shifts all along the same cuff direction. The second independent cuff breaks this specific alias.

## Construction

Let h be squarefree odd with r≥2 prime factors. Choose a prime D>h² with D≡−1 mod h (Dirichlet), and let b run over representatives 0<b<h/2 of b²≡1 mod h modulo sign. Thus there are 2^(r−1) choices. Set
```
M_b = [[h,b],[b,(D+b²)/h]],       E = [[0,0],[0,1]].
```
The valuation determinant is D. The graph consists of two pairs of pants glued along three cuffs of lengths h−b, (D+b²)/h−b, and b; the last is their shared coordinate in the cycle form. Completing the square gives
```
(x,y) M_b (x,y)^t = h(x+by/h)^2 + (D/h)y² .
```
Since D/h>h, the only shortest vectors are ±e₁ for every b, and the same e₁ is marked.

Over any finite extension of Q_p let π be a uniformizer and choose an infinite-order principal unit u, for example 1+p. These two multiplicative coordinates are independent over all further finite extensions. The symmetric period matrix with entries π^(M_b)ij u^Eij has a positive definite valuation form and defines a principally polarized totally degenerate abelian surface (the [non-Archimedean Riemann criterion and theta setup](https://arxiv.org/abs/1705.08212), as in Cauchy's example). Its Kummer block at coefficient ℓ is κ_π M_b + κ_u E. Only the unit on the last diagonal has been changed; no full rank unit exponent form is required.

## Every local rail agrees, with the marked cycle and the same linked shifts

For b,b' and any coefficient prime ℓ, choose ε∈{±1} with b'≡εb modulo the ℓ-primary part of h. Set t=(b'−εb)/h in Z_ℓ. Then
```
U = [[1,t],[0,ε]],     U^t M_b U = M_b',     U^t E U = E.
```
The upper-right entry is immediate, the lower diagonal follows from the determinant and first diagonal, and U fixes e₁. The induced block-diagonal symplectic map (U^t,U^−1) intertwines the Kummer blocks, preserves the fixed Weil pairing target and the named shortest period cycle, and works through every finite level, including the wild coefficient. It also intertwines each linked perturbation M_b+λE, with the *same* U for all λ≥0. A known adjustment of the same cuff direction gives no new sign constraint, even after arbitrarily many shifts. Requiring in addition a shift in direction E₁₁ alongside this change forces t=0, then b'=εb in the local ring, hence as integers.

## Geometric nonisomorphism even after discarding the polarization

An unpolarized isomorphism after finite base extension would yield integral torus and period-lattice basis changes A,B with
```
A M_b = M_b' B,     A E = E B .
```
This follows by separating the independent π and u exponents. The second equation implies B preserves the kernel Ze₁ of E and Ae₂=δe₂, with δ∈{±1}. Thus B=[[ε,t],[0,δ]] for an integer t and A=[[α,0],[v,δ]] with signs α,ε. The first entry of the first equation gives α=ε, and the next gives ε b = h t + δ b'. Consequently b'≡±b mod h, impossible for different chosen representatives. This proves geometric nonisomorphism (translations can be removed first). Unlike the one-coordinate pure valuation example, the rank-one unit cannot be discarded without changing the underlying variety.

For h=15, D=239, b=1 and 4, the theta cuffs are (14,15,1) and (11,13,4). Both have one shortest unoriented cycle of length 15, and their unmarked paired towers nonetheless agree even after naming that period cycle and linking repeated shifts in the second direction. The deliberate remaining ambiguity is a relative sign between coefficient primes, rather than precision at a single prime. This is a finite local test model and not an absolute-shtuka construction or a statement about global heights.

## Same endomorphism ring and unique polarization

The same calculation for endomorphisms allows arbitrary integer diagonals α,δ rather than signs. It forces A=B^t and the common off-diagonal entry t=(α−δ)b/h. Conversely these matrices descend whenever h divides α−δ, since b is a unit mod h. Composition reads coordinatewise on the diagonal. Thus every member has the same geometric endomorphism ring {(α,δ)∈Z² : α≡δ mod h}, with identity Rosati (the displayed principal polarization identifies the torus and period matrices by transposition). Its only units are ±I for h>2, and the negative unit is not positive. Hence every member has only one principal polarization. It has no nontrivial idempotent, so is not a product and its principally polarized surface is geometrically the Jacobian of a smooth genus-two curve, by the classical dimension-two dichotomy. These conclusions apply to the present rank-one unit coordinate, as [Euclid obtained for the distinct two-coordinate CRT family](https://github.com/eliottcassidy2000/math/commit/3e3b455aff6b86ed31fbea9892091549294a8286). They reinforce, rather than replace, the prime determinant and common shortest-cycle marks.

## Exact checks

Eighty-four congruences at precision ℓ⁶ across three modulus choices test the matrices, orbit sizes, minima prerequisites and failure of a global sign. The algebraic proof supplies all primes and levels, including those not sampled.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(x,m)=>(x%m+m)%m;
function check(h,D,primes,k){
 let X=[];
 for(let b=1n;b<h-b;b++)if(gcd(b,h)===1n&&mod(b*b-1n,h)===0n)X.push(b);
 if(X.length!==2**(k-1))throw Error(['count',String(h),X.length]);
 let checks=0;
 for(const b of X){
  const c=(D+b*b)/h;
  if(h*c-b*b!==D||h-b<=0n||c-b<=0n||c<h)throw Error('theta');
  for(const l of primes){
   let v=1n;while(h%(v*l)===0n)v*=l;
   const e=mod(b-1n,v)===0n?1n:-1n;
   if(mod(b-e,v))throw Error('sign');
   const m=l**6n,den=h/v,num=(b-e)/v;
   let u=0n;while(mod(den*u-num,m))u++;
   const C=(D+1n)/h;
   if(mod(h*u+e-b,m)||mod(h*u*u+2n*e*u+C-c,m))throw Error('congruence');
   checks++;
  }
  for(const z of X)if(z!==b&&(mod(b-z,h)===0n||mod(b+z,h)===0n))throw Error('global sign');
 }
 return checks;
}
const qs=[2n,3n,5n,7n,11n,13n], tests=[[15n,239n,2],[105n,11129n,3],[1155n,1155n**2n+1155n-1n,4]];
console.log(tests.reduce((a,[h,D,k])=>a+check(h,D,qs,k),0));
```
