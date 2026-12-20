# The Gold-32 bridge register is isometric, not convex

The [minimal geodesic bridge register](https://github.com/eliottcassidy2000/math/blob/a6884d2b0b5cd0805273769d138170e8b6f134da/research/elliptic-gold32-minimal-geodesic-bridge-register.md) saves every distance, but it does **not** save every shortest path. Its six-place core has 42 orders. The ambient convex hull has 72 orders, and already the union of intervals between *cross-component optimal pairs* fills all 72. The optional free tail pair doubles both numbers. Thus requiring all shortest paths rather than one needs 30 additional core orders (60 at start 55), not just the forced bridges.

## Common comparisons give the convex hull

In the permutohedron, the distance between two orders is the number of pair comparisons on which they disagree. A halfspace given by a fixed comparison is therefore geodesically convex. Conversely, if x is outside a nonempty convex set, choose a closest c in the set and follow the first step c→c' of a shortest path to x. Then c' is outside. Every z in the convex set must agree with c on the swapped comparison: otherwise c→c' reduces the distance to z by one and would lie on a shortest c-to-z path, a contradiction. Thus some common comparison separates x and the hull is exactly the set of orders satisfying all common comparisons.

In the six-place core put (A,B,C,D,E,F)=(340,543,1564,782,603,1865). The small component has block order [A,B] [C] [D] [E,F]; the large component has [A,D,C] [B,E,F]. They agree only that A,C,D precede E,F. Hence the hull consists of 3!·2!·6=72 orders: arrange the three forced early names, arrange the last two, then insert the unrestricted B in any of six places. The replay verifies that every such order lies on a cross-component optimal interval.

## Exact geodesic retention

For each ordered pair from the small to the large component, count shortest paths by directing all ambient adjacent swaps toward the target, keeping only swaps that decrease the inversion distance. Restrict the same recurrence to the register to get its count. Some pairs retain every path, but the smallest fraction is **1/8**. For example, from [B,A,C,D,E,F] to [D,C,A,B,E,F] there are 16 ambient shortest paths and two register paths. No smaller fraction occurs.

| Start | Cross pairs | Ambient shortest paths summed over pairs | Register paths | Cross pairs preserving every path |
|---:|---:|---:|---:|---:|
| 55 | 576 | 82692 | 31184 | 96 |
| 56 | 144 | 4394 | 1694 | 24 |
| 57 | 144 | 4394 | 1694 | 24 |

For the free tail pair at 55, if the ends agree on the tail there is no tail swap. If they disagree, one independent tail swap can go at any of d+1 slots around the d core swaps. This multiplies both shortest-path counts by the same factor, so the minimum fraction is unchanged.

The [B03 atlas distinction between finished square paths and incomplete routes](https://github.com/eliottcassidy2000/math/commit/1020290c773140d35b8) motivates tracking paths rather than just distances. The [matched-cut atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) motivates preserving directions before contraction. The [previous full relaxation census](https://github.com/eliottcassidy2000/math/blob/8622beaa6dcf39efe2b8a6fe41b01fd256724662/research/euler-gold32-relaxed-order-shortest-path-census.md) is a different question: the convex hull here is ambient and may include orders outside the first relaxation. This is order geometry for the fixed endpoint, not an elliptic rank conclusion.

```js
const R=(()=>{

function perm(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(b=>[x,...b]));}
const small=perm([0,1]).flatMap(x=>perm([4,5]).map(y=>[...x,2,3,...y]));
const big=perm([0,3,2]).flatMap(x=>perm([1,4,5]).map(y=>[...x,...y]));
const bridges=perm([4,5]).map(x=>[0,2,1,3,...x]);
const S=[...small,...big],R=[...S,...bridges],p=perm([0,1,2,3,4,5]);
const keys=z=>new Set(z.map(x=>x.join(""))), B=keys(R);
const d=(a,b)=>{const t=[];b.forEach((x,i)=>t[x]=i);let n=0;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)n+=+(t[a[i]]>t[a[j]]);return n;};
const hull=p.filter(x=>x.every((v,i)=>x.slice(i+1).every(w=>S.some(y=>y.indexOf(v)<y.indexOf(w)))));
const I=p.filter(x=>small.some(a=>big.some(b=>d(a,x)+d(x,b)===d(a,b))));
let n55=0,r55=0; const examples=[];const histogram={},fn=(z,k)=>{const a=z.slice();[a[k],a[k+1]]=[a[k+1],a[k]];return a;};
for(const x of small)for(const y of big){
 const t=y.join(""),F=new Map([[t,[1,1]]]);
 function get(a){let k=a.join("");if(F.has(k))return F.get(k);let n=[0,0];for(let i=0;i<5;i++){const z=fn(a,i);if(d(z,y)===d(a,y)-1){const r=get(z);n[0]+=r[0];if(B.has(k))n[1]+=r[1];}}F.set(k,n);return n;}
 const rr=get(x),v=rr.join();histogram[v]=(histogram[v]||0)+1;
n55+=2*(d(x,y)+2)*rr[0];r55+=2*(d(x,y)+2)*rr[1];if(rr[0]===8*rr[1])examples.push([x,y,rr]);
}
return {n55,r55,examples,small:small.length,big:big.length,bridges:bridges.length,hull:hull.length,I:I.length,
 rel:S[0].flatMap((v,i)=>S[0].slice(i+1).filter(w=>S.every(y=>y.indexOf(v)<y.indexOf(w))).map(w=>[v,w])),histogram};
})();
let all=0,kept=0,full=0,m=1;for(const [key,n] of Object.entries(R.histogram)){
 const [a,b]=key.split(",").map(Number);all+=a*n;kept+=b*n;if(a===b)full+=n;m=Math.min(m,b/a);
}
if(String([R.hull,R.I,all,kept,full,m,R.n55,R.r55])!=="72,72,4394,1694,24,0.125,82692,31184")throw Error(JSON.stringify(R));
console.log(R);
```
