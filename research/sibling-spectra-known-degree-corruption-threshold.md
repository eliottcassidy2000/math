# A known divisor degree changes the adversarial sibling threshold

In [the shared-core sibling law](https://github.com/eliottcassidy2000/math/commit/76c360cb39b0a7de6c7bfac801e8c6ffeba2829e), the r honest reports have the form H_i=D F_i, where the F_i are independent uniform monics of degree M over F_q. [Ramanujan's blind factor-vote decoder](https://github.com/eliottcassidy2000/math/commit/e2ba36122c2d7af258dd04b2cc62f3d40e8f1de0) tolerates fewer than one quarter adaptive corruptions over F₂ in the large-r limit. That decoder avoids dropping any true factor but can retain too many.

Suppose instead that **the degree k of D is known**, with k≥1. An observer can keep only degree-k divisors of the received reports. In this model the threshold is not determined by the smallest factor degree in the alphabet. If s is the smallest irreducible factor degree **of D itself**, and M≥s, the sharp threshold for unique identification against e adaptive replacements is
```
e/r = (1−q^(-s))/2.
```
For s=2 this is 3/8 over F₂. If M<s, every e<r/2 is correctable. This is an exact identifiability result for the abstract model with every degree-k monic admitted as a hidden divisor. It is sufficient for physical sibling charts with a known degree, but a restricted set of physical cores or observation of the star labels may permit more.

## Exact finite criterion and ambiguity certificate

Keep all monics of degree k dividing at least r−e received polynomials. Return a divisor only if it is unique. Implementation can enumerate the degree-k divisors of the gcds of all (r−e)-subsets.

For an alternative D', put G=gcd(D,D'), U=D/G, V=D'/G. Then U,V have equal degree, gcd(U,V)=1, and `D' | H_i` iff `V | F_i`. Let C(V) count those honest divisibilities. The exact worst-case certification condition on the clean tuple is
```
C(V)<r−2e for every U | D with deg U>0
and every monic V of the same degree with gcd(U,V)=1.
```
If it holds, any alternative gets fewer than r−e supports after e replacements. Conversely, if it fails, keep at least r−2e positions where D' already divides and complete a second clean tuple of degree-(k+M) monics divisible by D' at the other positions. The two tuples differ in at most 2e positions. Split those positions into two groups of size at most e, so one received word is within e of both clean inputs. Any decoder required to be correct on both must fail on at least one. This is a local unique-certification statement, not a claim that every fixed true divisor must lose under a particular tie-break rule.

Every admissible V has degree at least s. At degree s, U must be an irreducible factor of D of degree s. So the eligible V are all q^s monics of degree s if D has two distinct minimum-degree factors; if D has just one such factor, exclude exactly that monic. All higher-degree V have strictly smaller divisibility probability. There is always at least one eligible V at the minimum degree. For M≥s, averaging each of the finitely many indicators and comparing it to (r−2e)/r proves the sharp threshold. For M<s every alternative has no genuine support.

## The critical window sees common factors between competitors

For fixed D, M≥s and q, suppose `r−2e = r q^(-s) + z sqrt(r) + o(sqrt(r))`. In the limit only minimum-degree alternatives matter. Their centered support counts divided by sqrt(r) jointly tend to a mean-zero Gaussian vector indexed by eligible V, with covariance
```
Sigma(V,W) = 1_{deg lcm(V,W) <= M} q^(-deg lcm(V,W)) − q^(-2s).
```
This is the multivariate central limit theorem for independent uniform residuals, since joint divisibility is divisibility by the least common multiple. The limiting certification probability is the probability all Gaussian coordinates are below z. Even if the joint law is singular every coordinate has positive variance, so the event has no boundary mass.

* For s=1, M≥2, distinct linear counts have zero covariance and their limit is independent. At z=0 the probability is 2^(-q) if D has at least two distinct linear factors, and 2^(1−q) if it has just one, regardless of multiplicity. For the latter in binary this gives 1/2, instead of the blind factor-vote 1/4.
* For binary s=2 and M≥4, exclude the unique irreducible quadratic. The three eligible monics are X², (X+1)² and X(X+1). The two squares have zero correlation. The mixed term has correlation 1/3 with each. At z=0 the limiting probability is `1/8 + asin(1/3)/(2π)`. For the orthant identity, expand the product of the three negative-sign indicators. The odd sign products have expectation zero by central symmetry. Two signs have expectation 2 asin(rho)/π, by the angle between the two half-planes in a rotationally invariant Gaussian plane.
* Four binary siblings with one replacement give a finite contrast. At D=X the probability of unique certification is 5/16 for M≥1, since the other linear is the only competitor. For D=X²+X+1 and M≥4 it is 119/256. The joint eligibility bits for each residual depend only on its residue mod X²(X+1)², so the latter count stabilizes exactly at degree four. Ramanujan's degree-blind decoder has success about 0.054062 in the large-M regime for the same r and e.

## Archive transfers and replay

- [The shared-core gcd law](https://github.com/eliottcassidy2000/math/commit/76c360cb39b0a7de6c7bfac801e8c6ffeba2829e) leaves one common divisor and independent residuals. Here the known degree prevents retaining a strict multiple of that divisor.
- [The matched old/new spectral pair](https://github.com/eliottcassidy2000/math/commit/56abf4792a0d19e052ea21754ee029944c5b31be) also peels off a forced divisor. The critical Gaussian covariance here uses overlap of *competitor* factors rather than adjacent graphs.
- [The marked quartet noise bank](https://github.com/eliottcassidy2000/math/commit/a60ca414ac3ef37a63790b64b116e8c15b561152) uses distance between legal messages to separate actual errors from local votes. Here the alternative message pays a degree-preserving factor trade, and the exact overlap condition produces a Hamming midpoint.

The proof is for arbitrary q. The replay uses binary polynomials, directly tests every one-replacement report at small residual degrees for clear cases, and constructs explicit ambiguous replacements for the alternatives.

```js
console.log((() => {
const degree=x=>31-Math.clz32(x),range=(a,b)=>Array.from({length:b-a},(_,i)=>i+a);
function mod(a,b){for(let d;(d=degree(a)-degree(b))>=0;)a^=b<<d;return a;}
function mul(a,b){let r=0;for(;b;b>>>=1,a<<=1)if(b&1)r^=a;return r;}
function gcd(a,b){while(b)[a,b]=[b,mod(a,b)];return a;}
function test(g,M){
 const k=degree(g),Fs=range(2**M,2**(M+1)),Gs=range(2**k,2**(k+1)),Hs=range(2**(M+k),2**(M+k+1));
 const ratios=Gs.filter(h=>h!==g).map(h=>{const j=gcd(h,g);return range(2**(degree(h)-degree(j)),2**(1+degree(h)-degree(j))).find(v=>mul(v,j)===h);});
 let total=0,good=0,checks=0;
 for(const x of Fs)for(const y of Fs)for(const z of Fs)for(const w of Fs){
  const fs=[x,y,z,w], hs=fs.map(f=>mul(f,g));
  const clear=ratios.every(h=>fs.filter(f=>mod(f,h)===0).length<2);
  const legal=a=>Gs.filter(h=>a.filter(f=>mod(f,h)===0).length>=3);
  if(M<=3)for(let i=0;i<4;i++)for(const h of Hs){
   const report=hs.slice();report[i]=h;
   const targets=legal(report);
   if(!targets.includes(g))throw Error("lost honest");
   if(clear&&targets.length!==1)throw Error("false certificate");checks++;
  }
  const alt=Gs.filter(h=>h!==g&&hs.filter(f=>mod(f,h)===0).length>=2);
  if(clear!==(alt.length===0))throw Error("equivalence");
  for(const h of alt){
   const copy=hs.slice(), i=copy.findIndex(f=>mod(f,h)!==0);
   if(i>=0)copy[i]=mul(h,1<<M);
   if(!legal(copy).includes(h))throw Error("attack");checks++;
  }
  total++;good+=Number(clear);
 }
 return {g,M,total,good,checks};
}
return [[2,2],[2,3],[2,4],[6,2],[6,3],[7,2],[7,3],[7,4]].map(([g,M])=>test(g,M));
})());
```
