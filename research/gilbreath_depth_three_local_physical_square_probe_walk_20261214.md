# What it costs to move between squared-apex probes on the physical 64-chamber board

Use the [physical 64-chamber fan](https://github.com/eliottcassidy2000/math/blob/56b1457156cce7de873a39a857b4143e68b21bec/research/ramanujan_gilbreath_depth_three_64_chambers_tournament_address_and_linear_defect.md), the [eight-cycle sign lift](https://github.com/eliottcassidy2000/math/blob/348c38f9592a5e1d246af04d7e51e954cdbdbf2a/research/gilbreath_64_physical_chambers_fourier_spectrum_20261214.md), and [Shannon's four-read mod-three certificate](https://github.com/eliottcassidy2000/math/blob/9545ec3ca89cc53037f5ad999dc30e658003a234/research/gilbreath_mod_three_exact_physical_chamber_read_budget_20261214.md). These are exact properties of the six signed increment probes up to overall sign. They do not control the distribution of actual prime windows in the chambers.

1. A zero-error deterministic universal-square test mod 3 takes **five physical facet moves** in the worst case, even adaptively, if the start can be chosen freely. Four paid reads suffice along such a walk, allowing unmeasured intermediate chambers. This fixed walk works at every power of 3, and the move lower bound also holds at odd exponents.
2. Two randomized reads separated by **one physical facet move** have optimal worst-case rejection probability **4/9** with no false positives, even if the move can adapt to the first read. Uniform edges only give 1/4. This is a comparison of the squared reads at the endpoints of a single *genuine* facet; with unrestricted pairs, the known optimum is [6/11](https://github.com/eliottcassidy2000/abstract-structures/blob/c2f489609fc8a62fea44caa2f88bcd27a119538c/abstract-concepts/gilbreath-optimal-two-random-physical-ternary-reads.md). The optimized physical edge law works at every 3^a and is optimal at all odd exponents.

## Exact geometry and the five-move transcript

The six normalized apex rows are (1,r,t) with r∈{−2,0,2}, t=±1. Every modulus-3 projective tag has exactly one of these integer rows: the endpoint coefficients are units and the possible middle coefficients 0,±2 are distinct modulo 3. The code below represents a chamber by a raw-sign orthant and one of eight sectors. Take a ray from each side of a boundary segment, sum them with (1,1,1), then use the corresponding raw signs. This gives a strict point in the chamber. Differentiate the three actual rows of absolute differences at this point. This construction verifies that all 64 comparison addresses are distinct and every enumerated edge changes precisely one comparison.

As an example five-move walk, the strict witness triples in order are
```
 (1,2,4), (2,1,3), (2,−1,3), (1,−2,4), (−1,−2,4), (−2,−1,3).
```
Their normalized forms are
```
 (1,−2,1), (1,0,−1), (1,0,−1), (1,2,1), (1,−2,−1), (1,0,1).
```
Read at positions 1,2,4,6. Modulo 3 these are the four probes x+z, x−z, x+z±y (in a different order). Shannon's endpoint normalization establishes the same bank over every power of 3.

For the lower bound, on the input e₁ every read returns 1, so an adaptive algorithm has one fixed accepted walk on that transcript. The forms it reads must span rank three over F₃: otherwise adding any nonzero kernel vector to e₁ gives a bad input with the same transcript. To see it is bad, use that each first and last endpoint coefficient is a unit, and the three-element line e₁+span(k) would otherwise lie in the four unit endpoint vectors. An affine line in those vectors cannot occur: if it lies entirely in the coordinate plane y=0 and joins points from different axes, its third point has both endpoint coordinates nonzero; if it lies in one axis, its third point is zero. Zero cannot give the all-one transcript. The forms along a successful walk must therefore both exclude all bad all-one inputs and exclude bad all-zero inputs by full rank. Equivalently their entire visited set must contain a sound nonadaptive equality-of-squares bank. Exhaustive walk enumeration gives 0,0,0,0,0,128 successful ordered walks at lengths 0,…,5, respectively. The lift of the lower bound to odd exponent 2j+1 uses the inputs 3^j times the mod-3 vectors, even if the test can choose its next edge adaptively.

## One-edge randomized optimum

Types of *distinct* adjacent row pairs, with physical multiplicities, are:
    
| type | rows differ as follows | number of edges |
|---|---|---:|
| A | both r=0, flip t | 8 |
| B | keep a nonzero r, flip t | 8 |
| E | flip nonzero r and flip t | 8 |
| D | one r=0 and the other nonzero, flip t | 32 |
    
The other 40 edges have the same row, and are never useful for rejection. Raw sign reversals and reversal of the two endpoint coordinates preserve the graph and the set of bad inputs; in particular they interchange B and E under endpoint reversal. One can symmetrize a law without reducing its worst-case performance. Equivalently, for an upper bound it suffices to average the rejection rates over the bad-input orbits below. For a lower bound sample uniformly within the indicated edge type. The following rows are conditional rejection probabilities given that type, verified by the six listed forms and their pair multiplicities (all input signs on a support are equivalent under the symmetry):
    
| nonzero coordinates over F₃ | A | B | E | D |
|---|---:|---:|---:|---:|
| middle only | 0 | 0 | 0 | 1 |
| middle and one endpoint | 0 | 1 | 0 | 1/2 |
| middle and other endpoint | 0 | 0 | 1 | 1/2 |
| endpoints only | 1 | 1 | 1 | 1 |
| all three | 1 | 1/2 | 1/2 | 1/4 |
    
Write d for the mass on D and a for that on A, and divide the remaining mass equally between B and E. The three binding expressions are d, (1−a)/2, and 1/2+a/2−d/4. If all are ≥p then d≥p and a≤1−2p, giving p≤1−5p/4 or p≤4/9. Put (A,B,E,D) masses (1,2,2,4)/9 to attain 4/9. Uniform sampling over the 96 edges has minimum 24/96=1/4.

At a higher power, remove the common valuation. If the normalized input is bad mod 3, detection modulo 3 suffices. Otherwise its mod-three reduction is a nonzero endpoint vector. Normalize both compared forms to coefficient 1 at that endpoint. Their sums are units mod 3; hence their squares differ whenever the dot product of their difference with the *first nonzero off-endpoint digit* is nonzero mod 3. For the two possible endpoints and all nonzero off-endpoint digit pairs, the resulting profiles, in the same order of types, are
```
 (0,0,1,1), (0,1,0,1), (1,1,1,1), (1,1,1/2,1/2), (1,1/2,1,1/2).
```
The weighted law detects each with probability at least 2/3. If no off-endpoint digit survives at the tested precision, the input is universal at that precision. Scaling the mod-three bad inputs by 3^j gives the 4/9 upper bound for odd exponent 2j+1.


## Adaptivity does not improve a single physical move

At 3 any two equal squared outcomes can also arise from a good input: all-zero gives (0,0), and e₁ gives (1,1). Thus a zero-error rule must reject by seeing unequal squares. A deterministic adaptive strategy chooses chamber u and two neighboring chambers v₀,v₁, taking v_b after first bit b. There are 64·3²=576 strategies of this form. Consider the 18 bad inputs with middle coordinate nonzero (two have it alone, eight have one nonzero endpoint, and eight have both). Each of the 576 strategies rejects at most **eight** of these inputs. The enumeration below gives this exact maximum directly from the geometric forms. A uniform adversary on those 18 inputs bounds any randomized adaptive strategy by 8/18=4/9; the earlier nonadaptive law attains it. At every odd higher precision the same proof holds on the scaled test family (including the two scaled good inputs).

## Reproducible geometric walk enumeration

```js
function walkCertificate() {
const boundary=[[0,0,1],[0,1,2],[0,1,1],[0,1,0],[1,1,0],[2,1,0],[1,0,0],[1,0,1]],labs=[0,0,0,2,2,2,1,1];
const bits=[1,-1];const form=(s,j)=>{
 let a=boundary[j].map((v,i)=>(v+boundary[(j+1)%8][i]+1)*bits[(s>>i)&1]);
 let row=a.map((x,i)=>({x:Math.abs(x),v:Array.from({length:3},(_,j)=>(i===j?Math.sign(x):0))}));
 let sig=a.map(x=>x<0?1:0);
 while(row.length>1){row=row.slice(1).map((r,k)=>{const l=row[k],sg=Math.sign(l.x-r.x);if(!sg)throw Error("not strict");sig.push(sg===1?0:1);return {x:sg*(l.x-r.x),v:l.v.map((v,j)=>sg*(v-r.v[j]))};});}
 return {v:row[0].v.map(x=>row[0].v[0]*x),sig:sig.join(""),a};
};
const all=Array.from({length:64},(_,i)=>form(i>>3,i&7));const forms=[...new Set(all.map(o=>o.v.join(",")))].map(x=>x.split(",").map(Number));const ids=all.map(o=>forms.findIndex(v=>v.join(",")===o.v.join(",")));
const adj=Array.from({length:64},(_,u)=>[8*(u>>3)+(u+1)%8,8*(u>>3)+(u+7)%8,u^(8<<labs[u%8])]);
for(let u=0;u<64;u++)for(const v of adj[u])if([...all[u].sig].filter((x,i)=>x!==all[v].sig[i]).length!==1)throw Error("wrong adjacency");
const edges=adj.flatMap((l,u)=>l.filter(v=>v>u).map(v=>[u,v]));
const mod=(a,p=3)=>(a%p+p)%p,dot=(a,b)=>a.reduce((s,x,j)=>s+x*b[j],0),vectors=Array.from({length:27},(_,i)=>[i%3,Math.floor(i/3)%3,Math.floor(i/9)]);
const good=x=>x[1]===0&&!(x[0]&&x[2]);
const valid=Array.from({length:64},(_,i)=>i).filter(m=>m&&vectors.every(x=>{
const a=forms.filter((_,k)=>(m>>k)&1).map(v=>mod(dot(v,x)**2));return a.every(z=>z===a[0])===good(x);}));
let states=Array.from({length:64},(_,u)=>[u,1<<ids[u]]);
const hit=[];for(let d=0;d<=5;d++){hit.push(states.filter(([u,m])=>valid.includes(m)).length);states=states.flatMap(([u,m])=>adj[u].map(v=>[v,m|1<<ids[v]]));}

const badMiddle=vectors.filter(x=>x[1]!==0);
let adaptiveMax=0;
for(let u=0;u<64;u++)for(const v0 of adj[u])for(const v1 of adj[u]){
 let hits=0;
 for(const x of badMiddle){const b=mod(dot(all[u].v,x)**2);
  if(b!==mod(dot(all[b?v1:v0].v,x)**2))hits++;}
 adaptiveMax=Math.max(adaptiveMax,hits);
}
if(adaptiveMax!==8)throw Error("wrong adaptive census");

return {hit,forms,adaptiveMax};
}
if (walkCertificate().hit.join() !== "0,0,0,0,0,128") throw Error("wrong walk census");
```
