# Associativity improves the signed-square section ceiling to 347/576

**Dec 12, 2026.** At every depth k≥3, every section of the visible units of the dyadic signed-square order agrees with multiplication on at most **347/576** of uniformly chosen ordered pairs. This is an upper bound, not a determination of the optimum. It uses [Ramanujan's conjugate carry planes](https://github.com/eliottcassidy2000/math/commit/184926920365f8fdcc9d1982ea1fc57d82c10129) and the three-gauge test also observed by [Nemenyi](https://github.com/eliottcassidy2000/math/commit/10ed7a03da4cf7daa102aea655bbf064fb3853f1).

## Local test with the output retained

Use the notation of the conjugate-plane result: G₀ is the even-off-diagonal subgroup of visible G, G₁ the other coset, W and W′ the two order-four carry planes interchanged by G₁ and centralized by G₀. For a fixed right plane S, take the left plane ySy⁻¹ at a right representative y and output plane S at xy. The conjugation calibration preserves curvature (the coordinate change contributes only a linear hidden correction). The carry in plane coordinates is a&b and the local success condition is
```
(a&b) XOR F(a) XOR G(b) XOR H(a XOR b) = 0.
```
Here F,G,H are the left, right and output corrections. Their respective colors are their XOR sums. A simultaneous affine normalization puts F in the form F(a)=i·1[a=3], with G(0)=0; the other freedoms are exactly the linear part of G and the affine part of H. Indeed a common linear term on all three functions cancels, and three additive constants summing to zero cancel. The exact normalized enumeration below shows scores at most ten, and ten only when the three colors are a permutation of 0,1,2. Merging color 3 into color 0 is therefore safe for a lower bound of one on the deficit from ten whenever the three merged colors are not rainbow.

## A three-color group obstruction

For any finite group Q and any f:Q→F₃, let u be its color distribution, s=||u||², and δ the frequency at which f(x)+f(y)+f(xy)≠0 for independent uniform x,y. If the equation holds on (x,y), (y,z), (xy,z), (x,yz), associativity implies f(x)=f(z): the two expansions of f(xyz) are f(x)+f(y)−f(z) and −f(x)+f(y)+f(z). Each of the four tests has the same failure probability, so δ≥(1−s)/4. These failures are exactly triples with two matching colors and a different third. Each pair among x,y,xy is independent uniform. Counting color coincidences gives
```
P(not rainbow) = s + 2δ/3 ≥ (5/6)s + 1/6 ≥ 4/9.
```
The argument does not assume Q abelian or a 2-group.

## Global count

Write a,b for the merged W-color distributions on the even and odd halves and c,d for the W′ distributions. These are uniform over plane cosets. In each parity block the two inputs are independent; each input is also independent of the product with their respective uniform parity laws. Passing to the indicated plane-coset labels preserves those pairwise independences. For right plane W the four triples of color marginals are (a,a,a), (b,a,b), (c,b,b), (d,b,a), indexed by left/right parities even-even, odd-even, even-odd, odd-odd. For W′ they are (c,c,c), (d,c,d), (a,d,d), (b,d,c). The product blocks are well-defined because right multiplication by y takes the left plane into the right plane.

In each even-even block the plane is normal in G₀, so the triple is literally f(x),f(y),f(xy) on the finite quotient group G₀/S. This gives a deficit of at least 4/9 in each of the two partitions. The other block deficits are bounded below by one selected pairwise collision: respectively ||b||², ||b||², b·d and ||d||², ||d||², b·d. Both partitions count the same pairs, so the total mean deficit per 16 pairs is at least
```
[8/9 + 2||b||² + 2||d||² + 2b·d] / 8 ≥ 13/36.
```
For the inequality use 2||b||²+2||d||²+2b·d = ||b||²+||d||²+||b+d||² ≥ 1/3+1/3+4/3. The success ceiling is (10−13/36)/16 = 347/576. Without the associative four-test step these same output coincidences already give 29/48. The result is solely for this finite marked relay, not an absolute shtuka construction.

## Exact replay

```js
const best=[];
for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let k=0;k<4;k++){
 let hi=0;
 for(let x=0;x<16;x++)for(let y=0;y<64;y++){
  const lin=(t,a)=>(a&1?t&3:0)^(a&2?t>>2&3:0);
  let hits=0;
  for(let a=0;a<4;a++)for(let b=0;b<4;b++){
   const c=a^b;
   const lhs=(a&b)^(a===3?i:0)^(b===3?j:0)^lin(x,b);
   const rhs=(c===3?k:0)^(y&3)^lin(y>>2,c);
   hits+=lhs===rhs;
  }
  hi=Math.max(hi,hits);
 }
 const rainbow=[i,j,k].every(u=>u<3)&&new Set([i,j,k]).size===3;
 if(hi>10||(hi===10)!==rainbow)throw Error([i,j,k,hi]);
 best.push(hi);
}
let checks=0;
for(const [n,mul] of [[3,(x,y)=>(x+y)%3],[8,(x,y)=>((x>>2)^(y>>2))*4+((x+(x&4?-y:y))&3)]]){
 for(let i=0;i<3**n;i++){
  const f=Array.from({length:n},(_,j)=>Math.floor(i/3**j)%3);
  const N=[0,0,0];for(const v of f)N[v]++;
  const mass=N.reduce((s,x)=>s+x*x,0);
  let d=0,nonrainbow=0;
  for(let x=0;x<n;x++)for(let y=0;y<n;y++){
   const z=mul(x,y);
   d+=(f[x]+f[y]+f[z])%3!==0;
   nonrainbow+=new Set([f[x],f[y],f[z]]).size<3;
  }
  if(4*d<n*n-mass||3*nonrainbow!==3*mass+2*d||9*nonrainbow<4*n*n)throw Error(f);
  checks++;
 }
}
console.log({localTables:best.length,normalizedTrials:best.length*16*64,groupColorings:checks});
```
