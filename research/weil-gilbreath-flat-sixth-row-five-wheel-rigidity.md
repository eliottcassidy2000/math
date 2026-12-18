# The prime-five wheel forces long flat sixth rows onto a small boundary clock

The [changing-mask seam census](https://github.com/eliottcassidy2000/math/blob/b8fd670e67fd8a5e2d5d44ef437e8f0142c13d9f/research/hardy-gilbreath-flat-depth-six-seam-changing-masks.md) and [two-state automaton](https://github.com/eliottcassidy2000/math/blob/0db9f1064d3b67fa5daa7c9f08d867b0f2bbadb8/research/gilbreath-flat-sixth-seams-two-state-interval-automaton.md) show that real flatness does not by itself force sparse edits to an affine tape. Adding just the full prime-five wheel yields a different affine structure, even when the height sequence is not monotone and edits are unrestricted.

Take eight-gap blocks with heights U_j and U_j+Δ (the same positive Δ throughout), with one of the 64 odd-on-each-parity-class masks. Assume the entire sixth row in these blocks is exactly Δ. Let H be the largest gap. Then for positive prime endpoints all exceeding 5:

* **3 divides both heights** (indeed both are multiples of 6). The observation includes every intermediate prime, not just block boundaries.
* If **5 does not divide Δ**, all actual base heights in the run lie in an interval of width **9Δ**, even if the masks change. The constant 9 is attained by a synthetic flat tape avoiding 5.
* With one **fixed mask** and 5 not dividing Δ, the number of complete blocks is **O(log(2+H))**, with no sparse-progression premise.
* Allowing mask changes, all but two complement pairs still have an unconditional **O(log⁴(2+H))** block bound when 5 does not divide Δ. The exact exceptions are (46,209) and (116,139). Here we still get the height-range bound but not the same affine clock. The result says nothing about 5 dividing Δ or general higher-depth/unequal-height arrays.

## Why the mod-three test is absolute

If Δ is a unit mod 3, then either one gap height is zero mod 3, or both are nonzero with opposite signs. In the first case two occurrences of the nonzero sign among the gaps force a zero prime residue: zero steps do not change state and two equal nonzero steps cannot both stay in {1,2}. But both heights occur at least twice, by the odd weight condition. In the second case the signs must alternate to stay in {1,2}; then the indicated height occupies all four slots of one parity and none of the other, violating the odd condition. Thus 3|Δ. All eight gap residues are now U_j mod 3, so U_j must be zero mod 3, and primality beyond 5 makes all gaps even.

## The signed five-wheel graph

Divide residues by Δ mod 5. A block state is (mask m, initial prime residue x, lower height u) modulo 5. Retain it iff all nine boundary and internal endpoint residues stay nonzero as the eight gaps of normalized sizes u+bit(m,i) are added. The end residue is y. An allowed seam k from the flatness classification joins this state to (m xor (255 if k odd), y, u+k mod 5). Keep the *integer* k as its edge label, not just the modular increment. For a fixed mask use only the even steps. For a changing mask use each of the 32 complement pairs separately.

The replay finds at most eight states per pair. In every strongly connected component the integer k labels are differences of a single height potential φ; equivalently, each closed modular walk has zero **integer** drift. Erasing closed portions from a walk then leaves a simple path with the same net drift. The maximum absolute simple-path drift is 9. A witness starts in mask 46 with (x,u)=(1,2), followed by (46,1,3) and (209,4,3), using k=−4,−5. One can choose positive starting height sufficiently large in the required residue class. This is a flat, mod-five legal witness, not a prime run.

With a fixed mask each recurrent component is a directed cycle of length 1 or 2. The run visits only O(1) components and within that cycle returns to its starting height exactly. Thus its block-boundary primes sampled once per cycle form a genuine arithmetic progression of positive common difference S≤16H. Choose an odd prime q≪log(2+H) not dividing S: the Chebyshev lower bound for the logarithm of the primorial gives such a prime. Across every q successive sampled indices one value is divisible by q, and a value equal to q can occur at most once. This bounds each component segment, proving the stated logarithmic bound. In particular the arbitrary-binary-word witness for mask 23 no longer works when it must pass the mod-five read with Δ a unit.

## Mask flips and the CRT test

On a component write the actual lower gap height U_*+Δφ(v). The block total from state v is 8U_*+Δw(v), where w(v)=8φ(v)+popcount(mask(v)). Test whether
```
    b w(v) − a = η(v') − η(v)     on every internal edge v→v'.
```
The only exceptional pairs are 46 and 116 with their complements. Otherwise η takes at most four distinct values in each component and b≤8. The replay chooses a/b from one directed cycle and checks the relation, including cycles with different lengths. This gives the exact affine boundary law for every path in the component:

    b A_j = b A_0 + j(8bU_* + aΔ) + Δ(η(v_j)−η(v_0)).

A segment with more than eight states visits a state twice. On that actual closed subwalk the offset cancels and the endpoints strictly increase, so the slope is positive. Shorter segments cost only O(1). The slope is O(H) because the actual block sums are at most 8H and the return denominator b is bounded by eight. With at most four offsets, choose distinct odd primes q_v≪log(2+H) not dividing the slope or b; existence again follows from the primorial bound. CRT makes the corresponding linear vetoes hit the same index class modulo their product. At each such index the boundary is divisible by whichever q_v matches the current state; if it remains prime, it must equal that q_v, which can happen at most four times. Thus each component contributes O(log⁴(2+H)) blocks. No GRH or actual prime distribution assumption beyond the input primeness enters this argument.

## Replay and archive transfer

The integer checks below cover every mask, wheel state and seam. For the second potential, H in the checker is an array of vertex labels, not the gap cap.

```js
const bits=m=>Array.from({length:8},(_,i)=>m>>i&1),M=Array.from({length:256},(_,i)=>i).filter(m=>[0,1].every(r=>bits(m).filter((x,i)=>i%2===r&&x).length%2));
function diff(a){for(;a.length>1;)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));return a[0];}
const K={};for(const m of M){K[m]=[];for(let k=-7;k<=7;k++){
 const a=bits(m).concat(bits(m^(k%2?255:0)).map(x=>x+k));if([2,3,4,5,6,7].every(i=>diff(a.slice(i,i+7))===1))K[m].push(k);
}}
const A=M.filter(m=>m<128);
const mod=(x,p)=>(x%p+p)%p;
function graph(m,p,ds=1,wheel=[p]) {
 const stage=[],ids=new Map(),ind=[];const legal=x=>wheel.every(r=>x%r!==0);
 for(let i=0;i<2;i++)for(let x=0;x<p;x++)if(legal(x))for(let u=0;u<p;u++){
  const mask=m^(i?255:0);let y=x,good=true;
  for(const b of bits(mask)){y=mod(y+u+b*ds,p);if(!legal(y)){good=false;break;}}
  if(good){ids.set((i*p+x)*p+u,stage.length);stage.push([i,x,u,y,mask]);ind.push(0);}
 }
 const e=stage.map(([i,x,u,y,mask])=>K[mask].flatMap(k=>{const z=ids.get((((i^(k%2?1:0))*p+y)*p+mod(u+ds*k,p)));if(z===undefined)return [];ind[z]++;return [z];}));
 const q=stage.map((_,i)=>i).filter(i=>!ind[i]),H=stage.map(()=>1);
 for(let h=0;h<q.length;h++)for(const j of e[q[h]]){H[j]=Math.max(H[j],H[q[h]]+1);if(--ind[j]===0)q.push(j);}
 return {stage,e,cyclic:q.length<stage.length,max:Math.max(0,...H),n:stage.length};
}function details(m,p,even){
 const rows=[],ids=new Map();for(let i=0;i<(even?1:2);i++)for(let x=1;x<p;x++)for(let u=0;u<p;u++){
 const a=m^(i?255:0);let y=x,ok=true;for(const b of bits(a)){y=mod(y+u+b,p);if(!y){ok=false;break;}}
 if(ok){ids.set([i,x,u].join(","),rows.length);rows.push([i,x,u,y,a]);}}
 const E=rows.map(([i,x,u,y,a])=>K[a].flatMap(k=>{
 if(even&&k%2)return [];const key=[i^(k%2?1:0),y,mod(u+k,p)].join(","),j=ids.get(key);return j===undefined?[]:[[j,k]];}));
 const reach=(x,y)=>{const s=new Set([x]),q=[x];for(let i=0;i<q.length;i++){if(q[i]===y)return true;for(const [j] of E[q[i]])if(!s.has(j)){s.add(j);q.push(j);}}return false;};
 const R=E.map((x,i)=>x.filter(([j])=>reach(j,i)));
 return {rows,E,R};
}

const ex=[], max={span:0,phases:0,states:0};
for(const even of [true,false])for(const m of even?M:A){
 const d=details(m,5,even);
 max.states=Math.max(max.states,d.rows.length);
 for(let i=0;i<d.rows.length;i++){
  function span(v,seen,h){max.span=Math.max(max.span,Math.abs(h));for(const [j,k] of d.E[v])if(!(seen>>j&1))span(j,seen|(1<<j),h+k);}
  span(i,1<<i,0);
 }
 const seen=new Set();
 for(let i=0;i<d.rows.length;i++){
  if(seen.has(i))continue;
  const q=[i],phi=new Map([[i,0]]);seen.add(i);
  for(let t=0;t<q.length;t++)for(const [j,k] of d.R[q[t]]){
   const h=phi.get(q[t])+k;if(phi.has(j)){if(phi.get(j)!==h)throw Error("nonzero drift cycle");}
   else{phi.set(j,h);q.push(j);seen.add(j);}
  }
  if(!d.R[i].length)continue;
  const wt=v=>8*phi.get(v)+bits(d.rows[v][4]).reduce((a,b)=>a+b,0),cycle=[];
  function trace(v,path,s,l){for(const [j] of d.R[v]){
   const t=s+wt(v);if(j===i)cycle.push([t,l+1]);else if(!(path>>j&1))trace(j,path|(1<<j),t,l+1);
  }}
  trace(i,1<<i,0,0);
  const [a,b]=cycle[0];if(even&&(q.length>2||q.some(v=>d.R[v].length!==1)))throw Error("nonperiodic fixed-mask component");
  let fail=false;const H=new Map([[i,0]]);
  for(const v of q)for(const [j] of d.R[v]){
   const r=H.get(v)+b*wt(v)-a;if(H.has(j)&&H.get(j)!==r)fail=true;else H.set(j,r);
  }
  if(fail){if(even)throw Error("fixed-mask speed");ex.push(m);}
  else max.phases=Math.max(max.phases,new Set(H.values()).size);
 }
}
if(max.span!==9||max.phases!==4||max.states!==8||ex.join(",")!=="46,116")throw Error(JSON.stringify({max,ex}));
console.log(max,ex);
```

In the [bounded-error wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/a797f1373f686e766ee5e881d7e26de4eac19c00/abstract-concepts/gilbreath-wheel-exact-offset-veto-density.md), the offset alphabet was a starting assumption on a quadratic tape. Here a small alphabet is produced inside a particular flat real block class by a marked five-wheel residue state. The [quarter-clock note](https://github.com/eliottcassidy2000/math/blob/163a1af22214d5267de1a7d00b530aeb6f96762f/research/weil-gilbreath-quarter-clock-and-new-actual-endpoints.md) makes the complementary distinction between prescribed prime endpoints and exact consecutivity. This new necessary constraint does not show that a Gilbreath wall failure has the flat two-height form.
