# Stabilizer orbits give a two-star cap and rational reshuffle rank 157

Conditional on a Moore edge with a Gewirtz graph marked at both ends. The two-star cap is independent of characteristic. The rank claim is over the rationals and does not decide existence.

## Count orbits, not just order

Use the notation and fixed-set cover lemma in [the rank-136 argument](https://github.com/eliottcassidy2000/math/blob/117130ab31ce57df070922b30ed1c3cfef0ccd21/research/moore57-double-gewirtz-real-reshuffle-rank-at-least-136.md). A nonpersistent column strip P in row stars S gives 56 transposed matching automorphisms, one for each address of P. Normalize their targets by a fixed one of these automorphisms. They all then fix S pointwise. For any row r, the number of different targets they realize is at most the orbit size of r under the pointwise stabilizer of any subset T of S. If P is absent at r, the fixed-set cover lemma gives at least eight targets. Thus **every orbit of size below eight must lie entirely in S**.

The stabilizer census below covers all triples. Triples with trivial stabilizer force persistence; among all other triples, the least total number of points in sub-eight orbits is eight. If P occurs in three stars, it therefore occurs in at least eight stars, contradicting the previously proved four-star cap (alternatively use the five-point stabilizer-order bound). So a nonpersistent strip occurs at most twice. For pairs, the only allowable stabilizer profile is (1,1,9,9,36), on exactly 280 unordered pairs. These are the edges of the marked Gewirtz graph: orbit-stabilizer gives ordered-pair orbit size 560, the degree-ten orbital. The other 1,260 pairs force at least eight stars. The conclusions hold in both directions.

## Centered Gram calculation

For m persistent colors, remove their independent all-ones blocks as before; N=56(55−m). For each row strip, two row stars contribute at most 56² each, and the remaining 54 contribute at most 520 each to its squared Gram row sum, using the same agreement-size bound. Thus tr(G²) ≤ 34,352 N. The constant eigenvalue is 3136. Centering and applying Cauchy–Schwarz yields total rank at least

    m + 1 + ceil((56N − 3136)² / (34352N − 3136²)).

For 0≤m≤36 the minimum is **157**. For 0≤m≤34 it is **164**; the separate persistence bound excludes m=35, so ranks 157–163 would still require exactly 36 persistent colors. None of those ranks is shown attainable.

## Exact replay

The same standard generators as the rank-136 proof generate the full 80,640-element action. Nontrivial triple stabilizers are found by collecting triples in the fixed set of each nonidentity element; unlisted triples have all singleton orbits.

```js
const generators = ["(1,2)(4,6)(7,10)(8,12)(9,13)(14,19)(15,21)(16,22)(17,24)(18,25)(20,28)(23,31)(27,34)(29,37)(33,40)(39,45)(41,48)(42,50)(43,51)(44,53)(49,55)","(1,3,5,8,10,15)(2,4,7,11,16,23)(6,9,14,20,29,38)(12,17,22,30,21,25)(13,18,26,33,41,49)(19,27,35,43,52,31)(24,32,39,46,50,55)(28,36,44,53,56,48)(34,42)(37,45,51,40,47,54)"];
const n=56, id=Array.from({length:n},(_,i)=>i);
const gens=generators.map(s=>{
  const p=id.slice();
  for(const m of s.matchAll(/\(([\d,]+)\)/g)){
    const c=m[1].split(",").map(x=>+x-1);
    c.forEach((v,i)=>p[v]=c[(i+1)%c.length]);
  }
  return p;
});
const all=[], seen=new Set();
function add(p){
  const k=String.fromCharCode(...p);
  if(!seen.has(k)){seen.add(k);all.push(p);}
}
add(id);
for(let i=0;i<all.length;i++) for(const g of gens) add(all[i].map(v=>g[v]));
if(all.length!==80640) throw Error("group size");

const banks=[new Map(),new Map()];
for(let i=1;i<all.length;i++){
  const p=all[i], f=id.filter(j=>p[j]===j);
  for(let a=0;a<f.length;a++) for(let b=a+1;b<f.length;b++){
    const pair=f[a]*56+f[b];
    function add(bank,k){
      if(!bank.has(k))bank.set(k,[0]);
      bank.get(k).push(i);
    }
    add(banks[0],pair);
    for(let c=b+1;c<f.length;c++)add(banks[1],pair*56+f[c]);
  }
}
function profile(arr){
  const taken=new Set(), sizes=[];
  for(let r=0;r<56;r++)if(!taken.has(r)){
    const orbit=new Set(arr.map(i=>all[i][r]));
    for(const s of orbit)taken.add(s);
    sizes.push(orbit.size);
  }
  return sizes.sort((a,b)=>a-b);
}
const short=s=>s.filter(x=>x<8).reduce((a,b)=>a+b,0);
let pairHist={}, minTriple=56;
for(const a of banks[0].values()){
  const s=profile(a), k=s.join(",");
  pairHist[k]=(pairHist[k]||0)+1;
}
for(const a of banks[1].values())minTriple=Math.min(minTriple,short(profile(a)));
if(pairHist["1,1,9,9,36"]!==280 ||
   pairHist["1,1,2,4,8,8,16,16"]!==1260 ||
   Object.keys(pairHist).length!==2 ||minTriple!==8)throw Error("orbit census");
let min=Infinity,min34=Infinity;
for(let m=0;m<=36;m++){
  const N=56*(55-m), t=3136, b=(56*N-t)**2,d=34352*N-t*t;
  const r=m+1+Math.floor((b+d-1)/d);
  min=Math.min(r,min); if(m<=34)min34=Math.min(r,min34);
}
if(min!==157||min34!==164)throw Error("rank");
```

## Combined bound: 179

The [448 per absent star bound](https://github.com/eliottcassidy2000/math/blob/f5733b82e8dc58e47e158663cfa64fa5639d8ed0/research/moore57-double-gewirtz-real-reshuffle-rank-at-least-150.md) is independent of the new cap: a 14-agreement and an 8-agreement cannot be disjoint. Substituting 2·3136+54·448=30464 for 34352 in the preceding formula gives **179** uniformly, **187** for m≤34. Consequently, any rank from 179 through 186 requires 36 persistent colors. Both lower bounds are arithmetic, not feasibility claims.
