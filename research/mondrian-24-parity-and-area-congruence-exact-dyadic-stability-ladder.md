# Sharp positive area-error thresholds through the eleventh area bit

Extend the [parity-plus-mod-four threshold](https://github.com/eliottcassidy2000/math/blob/af9ab66cdd744c8e2d6dfbb3abb21c5c34832e23/research/mondrian-24-same-parity-area-threshold-and-realizable-mod-four-mask.md). Fix the published 24-piece contact graph, outside dimensions and width and half-height parities. Require each normalized area (width times half-height) to agree with the target modulo 2^k. The least possible maximum error, measured in **raw area**, for a distinct positive integer layout is:

| k | raw error | vertical contacts shifted to the right |
|---|---:|---|
| 1 | 7,920 | 5376, 7168 by +2 |
| 2–3 | 9,216 | 9408, 11088, 12663 by +2 |
| 4–6 | 9,600 | 6888 by +2 |
| 7–9 | 11,264 | 12663 by +2 |
| 10 | 22,528 | 12663 by +4 |
| 11 | 45,056 | 12663 by +8 |

The k=7–9 move changes exactly the same four joint mod-4 tile reports as the [last same-parity modular rival](https://github.com/eliottcassidy2000/math/blob/3b610fbb82b437f6f364c52d74f2e40b80babb18/research/ramanujan-mondrian-24-mod4-certification-by-lift-depth.md), on {11,12,14,18}; the changed widths differ by two mod four and the heights are unchanged. Its sharp positive threshold under the mod-512 area condition is therefore 11,264. At mod 1024, a positive layout with a nonpublished joint mod-4 report needs raw area error **at least 53,248**. This last figure is only a lower bound for that rival report; the cheap +4 move there keeps every mod-4 report unchanged.

## Cut proof and finite stop test

A tile with same-sign nonzero side changes of magnitudes a,b has error ah+bw±ab. On shrinking a<w,b<h, and the decrease is at least max(ah,bw); growing has the same lower bound. To check a cap E, it suffices to try 2|a, 4|b, a≤E/h and b≤E/w, testing divisibility by 2^(k+1) because errors are raw. No such changes occur at the table's caps. The cut–flow identity makes the sum of products of the side changes zero, so opposite-sign double changes are also impossible. Both axes therefore reduce to separate linear bounds and divisibility.

Use integer zero-boundary potentials t for coordinate changes 2t in width and 4t in full height. If t is nonzero, let s be the minimum valuation of its nonzero coordinates. The coordinates attaining s form a cut. Each crossing edge must allow a step 2^s in t and its raw area error for that step must be divisible by 2^(k+1). Conversely that step on an entire cut meets the bounds and congruences. Contract all failing edges; the cut exists exactly when a component escapes both terminals. Once s≥k congruences are vacuous and increasing s only raises weights. The exhibited cuts preserve coordinate order and actually give tilings.

For k=10, the same local double-change exclusion works at all E<53,248, even though it no longer works at every cap. For s=0, the congruence-forbidden edges alone connect each coordinate to a boundary on both axes, so all admissible t are even and no mod-4 report differs from the published one. This is the rival-specific lower bound.

```js
const calc=()=>{const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]];
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];

const w=V.map(([a,b])=>b-a),h=H.map(([a,b])=>b-a);
const vs=G=>[...new Set(G.flat())].sort((a,b)=>a-b);
function comps(G,W,P,E){
 const A=vs(G), d=new Map(A.map(t=>[t,t])), f=x=>d.get(x)===x?x:f(d.get(x));
 G.forEach(([a,b],i)=>{if(W[i]>E||P[i])d.set(f(a),f(b));});
 return [...new Set(A.map(f))].filter(z=>z!==f(A[0])&&z!==f(A.at(-1))).map(z=>A.filter(y=>f(y)===z));
}
function first(G,W,P){
 for(const t of [...new Set(W)].sort((a,b)=>a-b)){const C=comps(G,W,P,t);if(C.length)return [t,C];}
}

const v2=x=>{let k=0;while(x%2===0){k++;x/=2;}return k;};
const out=[];
for(let k=1;k<=11;k++){
const tests=[];for(let s=0;s<=k;s++){
 for(const [axis,G,opp,scale,r] of [["width",V,h,2,0],["height",H,w,4,1]]){
 const flags=opp.map(x=>r+s+v2(x)<k);
 const ans=first(G,opp.map(x=>x*scale*2**s),flags);
 if(ans)tests.push([axis,s,ans[0],ans[1]]);
 }}

tests.sort((a,b)=>a[2]-b[2]);
const [axis,s,E,C]=tests[0];
for(let i=0;i<24;i++)for(let a=2;a<w[i]&&a*h[i]<=E;a+=2)for(let b=4;b<h[i]&&b*w[i]<=E;b+=4){
 for(const d of [a*h[i]+b*w[i]-a*b,a*h[i]+b*w[i]+a*b])
 if(d<=E&&d%(2**(k+1))===0)throw Error("lost single-axis reduction: "+k);
}
if(axis!=="width"||C.length!==1)throw Error("expected coordinate cut");
const D=new Set(C[0]), Vtx=vs(V), inc=2**(s+1);
if(Vtx.some((x,j)=>j>0&&x+inc*+D.has(x)<=Vtx[j-1]+inc*+D.has(Vtx[j-1])))throw Error("order");
const mask=V.flatMap(([a,b],i)=>D.has(a)!==D.has(b)?[i+1]:[]);
if(Math.max(...mask.map(i=>inc*h[i-1]))!==E||mask.some(i=>inc*h[i-1]%(2**(k+1))))throw Error("witness");
out.push([k,E,inc,C[0],mask]);
}

if(first(V,h.map(v=>2*v),h.map(x=>v2(x)<10))||
   first(H,w.map(v=>4*v),w.map(x=>1+v2(x)<10)))throw Error("mod1024 locks both first increment bits");
for(let i=0;i<24;i++)for(let a=2;a*h[i]<53248;a+=2)for(let b=4;b*w[i]<53248;b+=4)
 for(const d of [a*h[i]+b*w[i]-a*b,a*h[i]+b*w[i]+a*b])
  if(d<53248&&d%2048===0)throw Error("lower bound at mod 1024");
return out;};
const a=calc();
if(a.map(z=>z[1]).join()!=="7920,9216,9216,9600,9600,9600,11264,11264,11264,22528,45056")throw Error("thresholds");
console.log(a);
```
