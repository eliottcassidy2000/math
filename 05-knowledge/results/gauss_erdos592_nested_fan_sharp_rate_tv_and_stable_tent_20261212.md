# Sharp rate-law distance in Darby's nested role-changing fan

2026-12-12. Uses [Erdős's actual nested shift-cone construction and strict capacity drop](https://github.com/eliottcassidy2000/math/commit/136c351343aca994ff83ebba6df88980eaa323ee). This is a different question from [Weil's gluing cost for two fixed canonical local laws](https://github.com/eliottcassidy2000/math/commit/5c6467fd77f2cb6c3a7539820c4b0534a81f9e4f): here the inner special spokes may depend arbitrarily on their tail tags and global seed. We optimize the **total variation distance of the entire limiting shared-fan rate**, not single-edge disagreement. Local tail rigidity comes from [Euclid](https://github.com/eliottcassidy2000/math/commit/eab04023028814a0685fb775024771af67db9217).

In the nested spreadable diagram at isolated-cone coverage e=28/43, the outer fan-rate law and every admissible inner fan-rate law differ by TV at least **9/86**, and the bound is sharp for these mixing measures. There is a stable finite fan test. This does not give an explicit upper bound below 28/43 for the whole actual ordinal graph, since the reduction to a nearly canonical nested spreadable law is not quantified here.

## 1. The visible rate

Use omitted bits, and let α be their conditional probability on the shared fan; the bits of the fan are i.i.d. conditional on the relevant latent variables, as in the cited nested construction. In the outer cone the fan consists of links. If the common old spoke is absent, the omission rate is zero; otherwise in a K-tag regime the rate is (t+1)/K when the shared pivot has tag t. This gives the following probability masses, given as numerators over 172:
```
 α         0    1/4   1/3   1/2   2/3   3/4    1
 outer    60     16    36    12    24     8   16
```
The weight of (t+1)/K in regime K is (K−t)/K², with regime weights 27/43 and 16/43. Its mean is 15/43.

## 2. The tent statistic

Write Y for omission of an inner special spoke, and b(T) for the outgoing tail omission probability at its tag T. Put g=E[Y(1−b(T)) | seed]. In a K-tag tail the available fractions of 1−b(T) are 1/K,…,1. The optimal g_K(α) fills the largest levels first; its polygon has nodes (j/K, j/K−j(j−1)/(2K²)). All α satisfy g≤g_K(α)≤g_3(α) for K=3,4; the latter inequality is checked at the union of the breakpoints. Define
```
 h(α)=g_3(α)−2α/3 = (1/3) min(α,1/3,1−α).
```
It ranges from 0 to 1/9. The requirement on the special spokes gives Eα≤15/43; the requirement on links they meet gives Eg≥13/43, since the ordinary tail spoke omission probability is 15/43. Hence E_inner h≥3/43. The outer table gives E_outer h=5/86. Thus the difference of expectations is at least 1/86; divide by the range 1/9 to get TV≥9/86.

**Sharp inner law.** Move 9/172 of mass from each of α=0 and α=1 to α=1/2 in the outer table. In the resulting law assign 48/172 of the zero atom and all 16/172 of the quarter atom to K=4; assign the rest to K=3. The K=4 mass is 16/43. At 0 and 1/4, g_4=g_3, so choose each special Y by spending its mass at the largest tail levels, using a fractional coin if needed. This gives Eα=15/43 and Eg=13/43 exactly, hence achieves coverage e in the inner cone by retaining each legally allowed link. The mass moved is 18/172=9/86. This is the closest possible inner fan-rate law to the outer one, not a way to make their flags agree.

## 3. Finite and perturbed test

For R fan bits use h of the empirical omission rate. Conditional on α its mean is at most h(α) by concavity, and at least h(α)−1/(6√R) by its 1/3-Lipschitz bound and the binomial variance. Thus exact model laws on an R-edge interface have TV at least
```
max(0, 9/86 − 3/(2√R)).
```
For a formulation with explicit slack, suppose every edge is required at least e−δ; suppose the inner outgoing tail omission functions are within average L¹ error ζ of a 3- or 4-level canonical tail, permitting the comparison regime to depend on the seed. Then Eg≥2(e−δ)−1 and Eα≤1−(e−δ). Bounding the g error by ζ gives E_inner h≥3/43−(8/3)δ−ζ. If the outer empirical-rate law is within TV η of the canonical outer empirical law, its h mean is at most 5/86+η/9. Therefore a shared interface requires
```
1/86 ≤ (8/3)δ + ζ + η/9 + 1/(6√R).
```
Neither this bound nor the exact TV optimum identifies a global δ without quantitative controls on both ζ and η *for the same extracted nested fan*. It isolates those two requirements instead of replacing them by an unsupported independence assumption.

## Replay

```js
const ok=x=>{if(!x)throw Error("failed")};
const A=[0,3,4,6,8,9,12]; // alphas in twelfths
const outer=[60,16,36,12,24,8,16], inner=[51,16,36,30,24,8,7], K4=[48,16,0,0,0,0,0]; // masses in 172nds
function G(k,a){
 const j=Math.min(k-1,Math.floor(a*k/12));
 return 24*k*j-12*j*(j-1)+2*(a*k-12*j)*(k-j); // g times 24 k²
}
let grid=0;
for(let a=0;a<=12;a++){
 ok(16*G(3,a)>=9*G(4,a)); // g3 >= g4
 ok(G(3,a)-12*a===6*Math.min(a,4,12-a));grid++;
}
const dot=(x,y)=>x.reduce((s,v,i)=>s+v*y[i],0);
ok(outer.reduce((s,x)=>s+x)===172&&inner.reduce((s,x)=>s+x)===172);
ok(dot(outer,A)===720&&dot(inner,A)===720);
ok(dot(outer,A.map(a=>Math.min(a,4,12-a)))===360);
ok(dot(inner,A.map(a=>Math.min(a,4,12-a)))===432);
ok(dot(K4,A.map(a=>16*G(3,a)-9*G(4,a)))===0);
ok(inner.reduce((s,x,i)=>s+Math.abs(x-outer[i]),0)===36);
const law=Array(A.length).fill(0);
for(const [k,p] of [[3,108],[4,64]]){
 law[0]+=p*(k-1)/(2*k);
 for(let j=1;j<=k;j++)law[A.indexOf(12*j/k)]+=p*(k+1-j)/(k*k);
}
ok(law.every((x,i)=>x===outer[i]));
console.log({grid,commonMass:154,denominator:172,minimumTV:"9/86"});
```
