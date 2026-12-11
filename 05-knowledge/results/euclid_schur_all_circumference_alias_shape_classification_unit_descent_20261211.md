# Unrestricted stable Schur alias shapes: only the dilated 30 doublets

In the cyclic Schur frequency observable at every circumference, the only possible nonzero signed differences of distinct same-winding stable inventories with equal primary trace are the old order-30 doublets, with the order-30 signed shape dilated by n/30 (up to translation and sign). In particular aliases occur exactly at multiples of 30 and harmonic 5 repairs them with the known gap 5. This closes the shape question left by [Riemann's unrestricted existence theorem and seven-core reduction](https://github.com/eliottcassidy2000/math/commit/9beea7f281b1533564f4a549fd6aabb23e9f9111) and uses the [previous classification through five prime factors](https://github.com/eliottcassidy2000/math/commit/9e8eaaab33d515caeb41f3fb813a2aeb89446938). This is not a statement about raw Rule 30 or Collatz convergence.

Radical 30030 is stripped by the [exact pair-window certificate](euclid_schur_six_prime_classification_30030_exact_pair_certificate_20261211.md) (also a different finite certificate by [Hadamard](https://github.com/eliottcassidy2000/math/commit/5566ff21b9bb3f5b621401fc29e4ff26f265a333)). The other six residual cores have only signed-single-root common readings left by Riemann. The missing step is to **strip large retained directions inside each cheap single-root row** rather than attempt a full row decode at gigantic conductor.

## Unit descent lemma

Call a pair (B0,q) rigid if in a q-residue chart over the B0-root field, two aligned neighboring rows with combined physical occupation cost at most 2B0 and the same nonzero reading have identical signed representations. The local degree test ensures rigidity whenever q*phi(B0)>3B0. Other instances below use exact local certificates.

Suppose an outer row, after normalizing its common signed-unit value to 1, represents 1 in a conductor M=q B0 with phase-coordinate cost at most 2M/R, where the outer prime R exceeds q. Separate the exponents modulo q. Over the B0-root field take the usual phase-aligned q rows of this inner chart. The equation “sum = 1” says that the q−1 rows other than the distinguished residue 0 have one common value T, and row 0 has value T+1, by the minimal polynomial 1+...+x^(q−1). If T were nonzero, the q−1 regular row centers form a consecutive path in the cyclic phase order (delete the distinguished center). The sum of *all* their costs is at most 2M/R < 2B0, so every adjacent regular pair is cheap. Rigidity forces their signed representations all equal. One shared phase across those q−1 centers alone costs at least B0*floor((q−1)^2/4)>2B0 for q>=5. In physical units the centers are on a uniform grid of spacing B0; unwrapping about the shared phase gives at least the median cost of that many distinct grid points. Contradiction.

Thus T=0. Keep only the distinguished residue, which still represents 1, and divide its exponents and the Fermi center by q. The remaining cost is at most 2B0/R, so the lemma can iterate. This is an implication for a *single cheap unit row*, not a claim that every arbitrary row has a zero mixed component.

## Descent of the six residual cores

Write each residual radical as B*R, with R outer. The table lists the successive conductors of its cheap unit rows:

| Outer radical | R | Path from B |
|---:|---:|---|
|510510|17|30030 → 2310 → 210|
|570570|19|30030 → 2310 → 210|
|746130|19|39270 → 2310 → 210|
|881790|19|46410 → 2730 → 210|
|9699690|19|510510 → 30030 → 2310 → 210|
|223092870|23|9699690 → 510510 → 30030 → 2310 → 210|

All arrows use the degree rigidity condition except for 30030→2310, 2310→210 and 2730→210. The first uses either exact pair certificate linked earlier. The second uses [Hadamard's 791 versus 420 pair test](https://github.com/eliottcassidy2000/math/commit/a8369913408bfb2aa72a50d1d2565adcf774ad45). For 2730→210 the maximum difference degree is floor(3*210/13)=48=phi(210). A nonzero difference must therefore be an integral scalar multiple of Phi_210. The explicit two-center median cost of Phi_210 is 3206 against the budget 420 (replay below). Consequently all the displayed paths are valid.

## Final small unit decoder

In the outer chart the physical labels x and B-phase labels e*x are related by a unit e mod B. After normalizing the signed-unit target globally to 1, the preceding descent for every outer row costing at most 2B keeps only sites divisible by S=B/210. Divide those physical labels and the center by S. Multiplication by S permutes the R residue labels, so the reduced chart still has all R rows representing a common unit, now at conductor 210. Its cheap rows have total divided costs bounded by the original divided cost. Every expensive outer row can be charged a fixed lower bound of 420 after division, because its original cost exceeded 2B.

Take circular distances as a relaxation. For the fixed retained cheap supports the sum of those distances is concave on each unit interval of the center (the only interior kinks are downward antipodal ones), so an integer center attains no higher cost. Translate that center to zero, and allow the common unit phase to be arbitrary to account for the translation. The expensive 420 charges do not change. This step is why the decoder's default charge is truncated at 420 rather than 421.

For any specified phase, and each R-residue, set C=min(420,floor((phi(210)−1)R/2)). A support costing <=C uses only that row's physical window [−C,C] with at most phi(210) consecutive powers in its phase clock. Reduce the desired phase relative to the first exponent modulo Phi_210 and modulo 3. The unique candidate signed word is read by mapping 2→−1; if no word fits, or it exceeds C, use C+1. This can undercharge but cannot overcharge an actual signed representation. Finally cap the charge at 420, to include the expensive outer rows. Minimizing the sum over all common unit phases gives
```
R    certified lower     allowed divided budget
17          5260                  3570
19          6300                  3990
23          7980                  4830
```
All impossible. This strips the largest prime at each residual core. For an arbitrary-power block the initial rescaling and the subsequent deletions carry the original signed moments exactly as in the marked divisor reduction; we impose neither moment on the local relaxation. With every residual core now closed, every genuine alias reduces to the order-30 shape in the previously classified terminal frame.

## Integer replay of the local exception, path checks and final decoder

```js
function cycl(M){
 const D={};for(let m=1;m<=M;m++)if(M%m===0){
  let f=Array(m+1).fill(0);f[0]=-1;f[m]=1;
  for(const [d,b] of Object.entries(D))if(m%d===0){
   const q=Array(f.length-b.length+1).fill(0);
   for(let i=f.length-1;i>=b.length-1;i--){
    const x=f[i],j=i-b.length+1;q[j]=x;
    if(x)for(let k=0;k<b.length;k++)f[j+k]-=x*b[k];
   }
   if(f.some(Boolean))throw Error("nonzero remainder");f=q;
  }D[m]=f;
 }return D[M];
}
function decodeUnits(B,R){
 const F=cycl(B),d=F.length-1, V=[];let v=Array(d).fill(0);v[0]=1;
 for(let i=0;i<B;i++){V.push(v);const t=v.at(-1);v=[0,...v.slice(0,-1)].map((x,k)=>((x-t*F[k])%3+3)%3);}
 if(v.some((x,i)=>x!==+(i===0)))throw Error("period");
 const cap=Math.min(2*B,Math.floor((d-1)*R/2)),cost=new Int32Array(B);let e=1;while(e*R%B!==1)e++;
 for(let a=0;a<R;a++){
  let S=[];for(let j=-cap;j<=cap;j++)if((j-a)%R===0)S.push(j);
  if(S.length>d)throw Error("width");
  const shift=(e*S[0]%B+B)%B;
  for(let j=0;j<B;j++){
    const u=V[(j+B-shift)%B];let z=0;
    for(let i=0;i<d;i++)if(u[i]){if(i>=S.length){z=cap+1;break;}z+=Math.abs(S[i]);if(z>cap){z=cap+1;break;}}
    cost[j]+=Math.min(z,2*B);
  }
 }
 return {B,R,degree:d,cap,min:Math.min(...cost),budget:B*R,at:cost.indexOf(Math.min(...cost))};
}
const F=cycl(210),A=F.flatMap((x,i)=>Array(Math.abs(x)).fill(13*i));let best=Infinity;
for(let j=0;j<=A.length;j++){
 const Z=A.slice(0,j).concat(A.slice(j).map(x=>x-210)).sort((a,b)=>a-b);
 const c=Z[Z.length>>1];
 best=Math.min(best,Z.reduce((a,x)=>a+Math.abs(x-c),0));
}
if(best!==3206)throw Error(best);
for(const [B0,q,phi] of [[2310,17,480],[2730,17,576],[30030,17,5760],[510510,19,92160]])
 if(q*phi<=3*B0)throw Error("degree");
const want=[5260,6300,7980],got=[17,19,23].map(r=>decodeUnits(210,r).min);
if(JSON.stringify(got)!==JSON.stringify(want))throw Error(got);
console.log({local:best,unit:got});
```
