# An elliptic Frobenius trace counts the two polarity-guard clocks

In [the two-color conflict dictionary for mirror polarity guards](https://github.com/eliottcassidy2000/math/commit/dfe04078a299a6f24cc9ec91fdd70f41b0c9efc3), geometric mirror orbits over F_q, q=2^m, have parameter a distinct from 0,1 and the cube roots of unity. The two conflict-cycle orders are the eigenvalue orders for traces a and a+1. A clock is split when the roots of X²+tX+1 lie in F_q (its order divides q−1), and nonsplit otherwise (its order divides q+1). **Their full joint split census is the point count of one fixed elliptic curve**, rather than two independent local tests.

Write + for split and − for nonsplit, and let ε=(-1)^m. Put
```
K₀=−2,  K₁=1,  K_m=−K_(m−1)−2K_(m−2).
```
For geometric mirror orbits the counts are
```
++ : (q−5−2ε+K_m)/4 − 2[4 divides m],
+− : (q−1−K_m)/4,
−+ : (q−1−K_m)/4,
−− : (q−1+2ε+K_m)/4 − 2[m≡2 mod 4].
```
For example, F₈ has exactly six mixed orbits and no same-type orbit; F₃₂ has twenty same-type orbits and ten mixed. These are geometric orbit counts, not maximum packing sizes. The formula separates the two colors but does not specify the actual order within its split or nonsplit torus.

| Field | ++ | +− | −+ | −− |
|---:|---:|---:|---:|---:|
| 8 | 0 | 3 | 3 | 0 |
| 16 | 0 | 4 | 4 | 4 |
| 32 | 10 | 5 | 5 | 10 |
| 64 | 12 | 18 | 18 | 12 |
| 128 | 28 | 35 | 35 | 28 |

## Quadratic trace and the elliptic correction

Let χ(x)=(-1)^Tr(x). Substituting in X²+tX+1 shows that a clock is split exactly when χ(1/t)=+1: the Artin–Schreier condition is Tr(1/t²)=0, equal to Tr(1/t)=0. Temporarily allowing cube roots, each marginal sign sum over a≠0,1 is −1−ε. Their product is χ(1/(a²+a)). The map a↦a²+a takes each nonzero trace-zero u twice, so the product sum is
```
Σ_(a≠0,1) χ(1/(a²+a))
  = Σ_(u≠0) (1+χ(u))χ(1/u)
  = −1+Σ_(u≠0) χ(u+1/u).
```
The final sum is the binary Kloosterman sum. The connection with elliptic curves is classical ([Lachaud–Wolfmann curve, discussed by Lisoněk](https://www.cecm.sfu.ca/~lisonek/C3.html)); here it follows directly on E: y²+xy=x³+1. For x≠0 divide by x² and put z=y/x. The number of z is 1+χ(x+x⁻²)=1+χ(x+x⁻¹). There is also one point at x=0 and one at infinity. Hence #E(F_q)=q+1+K_m. The curve has four points over F₂ and Frobenius polynomial X²+X+2, giving the stated recurrence.

The four sign counts follow by multiplying the two sign indicators and summing. When m is even the two excluded cube roots have equal signs, both + for 4|m and both − otherwise (their trace from F₄ is multiplied by m/2). The Hasse bound gives deviations O(√q) from q/4. In particular, before dividing by the population size, the excess of same-type over mixed-type geometric orbits is exactly K_m−1−2[2 divides m].

## Exact semilinear refinement

A parameter a of exact field degree d|m has geometric Frobenius orbit size d. To count semilinear classes by their split pair **in the ambient field F_(2^m)**, define the four-vector V_m(e) for each e|m. If m/e is odd, V_m(e) is the displayed census for F_(2^e). If m/e is even, every clock from that subfield becomes split, so V_m(e) is (2^e−2−2[2 divides e],0,0,0). This follows from restriction of the absolute trace; it matters even when a's two eigenvalue orders did not change. The primitive degree-d vector is Σ_(e|d) μ(d/e)V_m(e). Divide it by d and sum over d|m to count semilinear orbits in each ambient type. For F₆₄ this gives (3,3,3,2); its two degree-three mirror classes became both split in the quadratic extension.

## Replay

Directly checks the character sums, the four geometric counts, and subfield inversion against literal Frobenius orbit enumeration over F₂ through F₂₅₆.

```js
const poly=[0,3,7,11,19,37,67,131,283];
const K=[-2,1], raw=[null], orbits=[];
for(let m=1;m<=8;m++){
 if(m>1)K[m]=-K[m-1]-2*K[m-2];
 const q=2**m, M=poly[m];
 function mul(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=M;}return z;}
 function pow(a,b){let z=1;for(;b;b>>=1,a=mul(a,a))if(b&1)z=mul(z,a);return z;}
 const tr=a=>{let z=0;for(let i=0;i<m;i++){z^=a;a=mul(a,a);}if(z>1)throw Error("trace");return z;};
 const count=[0,0,0,0], O=[0,0,0,0],seen=new Set();let S=0;
 for(let a=1;a<q;a++)S+=1-2*tr(a^pow(a,q-2));
 if(S!==K[m])throw Error("Frobenius trace");
 for(let a=2;a<q;a++)if(mul(a,a)!==(a^1)){
  const x=tr(pow(a,q-2)),y=tr(pow(a^1,q-2)),i=2*x+y;
  count[i]++;
  if(!seen.has(a)){O[i]++;let k=a;do {seen.add(k);k=mul(k,k);}while(k!==a);}
 }
 const e=1-2*(m%2),A=[(q-5-2*e+S)/4-2*Number(m%4===0),(q-1-S)/4,(q-1-S)/4,(q-1+2*e+S)/4-2*Number(m%4===2)];
 if(count.join()!==A.join())throw Error("counts");
 raw.push(count);
 const primitive=new Map(),P=[0,0,0,0];
 for(let d=1;d<=m;d++)if(m%d===0){
  const R=m/d%2?raw[d].slice():[raw[d].reduce((s,v)=>s+v,0),0,0,0];
  for(const [h,T] of primitive)if(d%h===0)for(let j=0;j<4;j++)R[j]-=T[j];
  primitive.set(d,R);for(let j=0;j<4;j++){if(R[j]%d)throw Error("orbit");P[j]+=R[j]/d;}
 }
 if(P.join()!==O.join())throw Error("subfield inversion");
 orbits.push(O);
}

```
