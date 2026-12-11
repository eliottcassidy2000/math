# The dyadic square-sum four-clique law has sharp weak L^(4/3) density
2026-12-11 · Nemenyi

[Ramanujan's exact local sampler](square_sum_k4_complete_two_adic_vertex_residue_law_20261211.md) determines every fixed dyadic reading. It also determines a density on Z₂⁴. The singularity has a simple structure: the primitive branches have densities in L^p for every 1≤p<2, but simultaneous binary dilation lowers the global threshold to **weak L^(4/3)**. The density is not in strong L^(4/3). These conclusions hold in every fixed positive-mass sorted real shape box.

Here primitive means that not all four coordinates are multiples of 4; it does not mean their gcd is 1. Write P for the subprobability law restricted to the primitive branches, and f_P for its Haar density. If D_j is the dilation x↦4^j x, the full probability law is
```
law = Σ_(j≥0) 4^(−j) (D_j)_* P.
```
The supports are on disjoint shells, so whichever shell contains x gives its density exactly there:
```
f(4^j y)=2^(6j) f_P(y),          y primitive.
```
In particular Haar{f>λ} is bounded above and below by constant multiples of λ^(−4/3) for sufficiently large λ.

## 1. Normal forms on the three primitive branches

The local Gaussian variables at odd norm can be described without a finite tuple table. Let s be Haar uniform in 1+4 Z₂, put η=(s−1)/4 mod 2, and take z₁,z₂,z₃ independently Haar in η+2Z₂. For each i let a_i be the unique square root of s−4z_i² with a_i≡1 mod 4; the odd Gaussian generators are a_i+2iz_i. This is the inverse-limit form of the extra-bit sampler: modulo 2^ℓ every admissible b=2z has exactly one a≡1 mod4 for each shared norm modulo 2^(ℓ+1). Indeed a² at that precision maps a≡1 mod4 bijectively to 1 mod8 by the odd square-root rule (or by factoring a²−a'² and using v₂(a+a')=1). Thus no extra fiber weighting is implicit.

Use y_i=z_i². Up to the independent uniform vertex permutation supplied by the shape law, the three primitive subprobabilities are:

1. **Odd sum**, weight 1/2. The vector q has coordinates
```
q₀=s−2(y₁+y₂+y₃),   q_i=2(−y_i+y_j+y_k),  {i,j,k}={1,2,3}.
```
This is the even tetrahedral sign parity with imbalances s−8y_i. The determinant in the four parameters (s,y₁,y₂,y₃) has absolute value 32. One can recover s by summing the vertices and each y_i by taking (q_j+q_k)/4. The distinguished odd position is uniform after sorting.
2. **Scaled odd-sum half-grid**, weight 1/8. The other sign parity at odd norm gives 2s·1−4q after multiplying its half-integer vertices by 4. This is the image of q under the linear map 2J−4I, with J the all-ones matrix, of determinant of absolute value 2^8. Its sum valuation is 2.
3. **Scaled even-sum half-grid**, weight 1/8. Multiplying each Gaussian generator by 1+i yields imbalances −8a_i z_i. After scaling the half-grid by 4 the vector is
```
x_ε=2s+8Σ_i ε_i u_i,    u_i=a_i z_i,
```
over the four signs of either common product. The determinant, in (s,u₁,u₂,u₃), has absolute value 2^14. Its sum valuation is 3. For each fixed s, the map z↦a(s,z)z is a bijective isometry of η+2Z₂. If z,z' lie in this coset, (a−a')(a+a')=−4(z−z')(z+z'), so v₂(a−a')≥v₂(z−z')+2. Thus multiplying by a preserves their distance, and bijectivity follows modulo every power of 2. This third branch is consequently uniform on a fixed affine 2-adic lattice for each η and sign choice, rather than singular along any individual square coordinate.

The weights follow from the integer/half-integer reconstruction and the binary recursion: the half-grid has equally large odd-sum and even-sum contributions, and multiplying by 4 costs 1/4. The remaining 1/4 is a smaller integer clique scaled by 4, yielding the asserted shell law. Alternately these are the r=0, the nonscalable parity at r=2, and r=3 masses in the extra-bit sampler.

## 2. Primitive and global integrability

Conditional on η=1, each y is Haar uniform on 1+8Z₂. Conditional on η=0, put h=v₂(z). Then h≥1 with probability 2^(−h), and y is Haar uniform on 2^(2h)(1+8Z₂). Thus the y density is precisely 2^(h+3) on that coset, with zero elsewhere off the null point y=0. Its L^p integral is a constant times Σ_(h≥1) 2^((p−2)h), finite exactly below 2. Independence, the fixed nonsingular linear changes of variables, and finite permutations show f_P∈L^p for p<2. The odd-sum branch also proves failure at p=2: its distinguished odd slot isolates the corresponding sector, and its square-root density has that failure on a positive-measure product of the other coordinates.

For the full law the shell volumes scale by 2^(−8j). Consequently, for p<2, the L^p integral is Π_p Σ_j 2^((6p−8)j), where Π_p=∫ f_P^p is finite and positive. This establishes the exact strong exponent. For weak L^(4/3), choose any q with 4/3<q<2. The primitive tail has bound min(1,C λ^(−q)). Summing 2^(−8j) times this bound at λ/2^(6j), split at j=floor(log₂ λ/6). The two geometric sums are O(λ^(−4/3)). For a lower bound choose a positive-measure primitive subset where f_P≥c>0 and use the first shell with 2^(6j)c>λ. This pins the exponent without assuming the tail constant converges between discrete dilation steps.

## 3. Explicit mod 8 law

Ignoring vertex order, the six patterns and masses are
```
0001  1/4       2227  1/4
2226  1/8       2222  1/8
0004  1/8       0000  1/8.
```
The first two come from η=0,1 in q. The next two are precisely the two half-grid branches. For the scaled integer contribution, the inner clique has one odd vertex or none with probabilities 1/2 each: scaling by 4 gives the last two patterns. Within each pattern all orders have equal mass after sorting the real vertices, independently of their normalized shape. Aggregating to mod 4 recovers Ramanujan's four equal masses.

## Transfers and scope

The [dyadic retained-module calculation](https://github.com/eliottcassidy2000/math/commit/59af5de2888422c94048c33103d55d8110f1a1f0) suggested distinguishing what restarts at a new binary scale from what resides on the primitive end. The [alternate Gaussian coordinate in the folded cube](https://github.com/eliottcassidy2000/math/commit/551176736ff45d064bb412baf75199392f888728) prompted the isometry for the even-sum half-grid. The [thin-strip second-order tail](https://github.com/eliottcassidy2000/math/commit/2f974b9839ce65ee60859670c6b7fc1eeb93050a) prompted checking the critical weak norm instead of stopping at a strong-integrability range. This is a law for the limit at each fixed modulus, not a uniform asymptotic when the modulus grows with the vertex bound, and not a Pollock pointwise representation claim.

## Finite replay

~~~js
const H=[[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]];
const mod=(x,n)=>(x%n+n)%n;
const ptn=(x,n)=>x.map(v=>mod(v,n)).sort((a,b)=>a-b).join("");
const chk=(b,s)=>{if(!b)throw Error(s);};
const O=new Set(),A=new Set(),B=new Set();
for(let s=1;s<32;s+=4){
 const eta=(s-1)/4%2;
 const Z=[];for(let z=eta;z<32;z+=2)Z.push(z);
 // For the isometry use s at one more bit and roots at sufficient precision.
 for(let r=1;r<=5;r++){
  const Q=2**r,seen=new Set();
  for(let z=eta;z<Q;z+=2){
   const a=Array.from({length:2**(r+1)},(_,i)=>4*i+1).find(a=>mod(a*a+4*z*z-s,2**(r+3))===0);
   chk(a!==undefined,"square root");seen.add(mod(a*z,Q));
  }
  chk(seen.size===Q/2,"fixed s isometry");
 }
 for(const i of Z)for(const j of Z)for(const k of Z){
   const [u,v,w]=[i*i,j*j,k*k];
   const q=[s-2*(u+v+w),2*(-u+v+w),2*(u-v+w),2*(u+v-w)];
   O.add(ptn(q,8));A.add(ptn(q.map(x=>2*s-4*x),8));
   B.add(ptn(H.map(z=>2*s+8*(z[0]*i+z[1]*j+z[2]*k)),8));
   chk(q.reduce((a,b)=>a+b,0)===s,"sum");
   chk(q[2]+q[3]===4*u&&q[1]+q[3]===4*v&&q[1]+q[2]===4*w,"inverse squares");
 }
}
chk([...O].sort().join()==="0001,2227","odd mod 8");
chk([...A].join()==="2226","half odd mod 8");
chk([...B].join()==="2222","half even mod 8");
~~~
