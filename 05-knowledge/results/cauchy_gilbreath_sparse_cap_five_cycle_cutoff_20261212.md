# Two intervening gaps suffice for fast ternary entry on the 7-wheel

For cap-five half-gaps on the wheel modulo 105, assume successive 5s have index distance at least \(k\). If \(k\ge3\), the 15th absolute-difference row is ternary. If \(k\ge6\), the 14th row is already ternary. These depths are exact for \(3\le k\le5\) and \(k\ge6\), respectively, on the wheel. For \(k=2\), the cap-five periodic example keeps a 3 at some position at every depth. The upper bounds apply to locally qualifying consecutive prime windows above 7, not to arbitrary prime prefixes.

This sharpens [Parmenides's sparse-gap route](https://app.slack.com/archives/C0CR5PHT4LR/p1797064107254819), which obtained depth 27 under distance 15. It combines the [cap-five maximum-cone graph](./cauchy_gilbreath_cap_five_ternary_cutoff_20261212.md) with the structural compression below. Precisely, distance 3 means two intervening gaps, and the theorem only addresses the value 3, not binary extinction.

## The underlying five-cycle

The first difference of adjacent half-gaps cannot be 3: both candidate pairs, \(1,4\) and \(2,5\), have equal nonzero ordinary increments modulo 3. A first-row 4 cannot abut a first-row 0, as an equal pair next to a \((1,5)\) pair would repeat 1 or 5, also forbidden modulo 3. Thus the second row is bounded by 3.

For a 3 at depth \(2+t\), its second-row cone must be in \(\{0,3\}\) with an odd Lucas probe. If all its second-row entries were 0, the probe fails. Otherwise its first-row cone belongs to a single connected component of the first-row alphabet under equality and difference 3. The only nontrivial component is \(\{1,4\}\). Therefore its original half-gaps walk precisely on the five-cycle \(1-2-3-4-5-1\), where the closing edge has difference 4 and every other edge difference 1. The second row records changes between the two edge colors.

Track a state \((x,a,b,j)\): residue \(x\) of the first site, final pair of gaps \(a,b\) on the cycle, and age \(j\) of the last 5, truncated at \(k-1\). When neither of the first two gaps is 5, any compatible initial age is allowed. The no-prehistory case uses \(j=k-1\). Transfer checks the next unit site, cycle edge, and age. This graph accounts for every possible maximum cone. At \(k=3\) it has only 108 states and 116 edges, with longest path 14. An exact Pascal read kills every path that could give a 3 at depth 15. At \(k=6\) it also kills every candidate at depth 14. For all larger distances monotonicity gives the latter bound. The two finite witnesses below give the matching depth 14 at distance 5 and depth 13 with a single 5. For \(k=2\) the previous repeating 28-gap word qualifies because adjacent 5s are forbidden by mod 3 and its cyclic high mask is not four-periodic.

## Exact replay

```js
function scan(k){
 const W=105,unit=x=>x%3&&x%5&&x%7,G=new Map(),id=(x,a,b,j)=>(25*x+5*(a-1)+b-1)*k+j;
 for(let x=0;x<W;x++)for(let a=1;a<=5;a++)for(let b=1;b<=5;b++){
  if(!unit(x)||!unit(x+2*a)||!unit(x+2*a+2*b)||![1,4].includes(Math.abs(a-b)))continue;
  const J=b===5?[0]:a===5?[1]:Array.from({length:Math.max(1,k-2)},(_,j)=>j+Math.min(2,k-1));
  for(const j of J){
   const e=[];for(let c=1;c<=5;c++){
    if(![1,4].includes(Math.abs(b-c))||!unit(x+2*a+2*b+2*c)||(c===5&&j<k-1))continue;
    e.push([id((x+2*a)%W,b,c,c===5?0:Math.min(j+1,k-1)),c,+((Math.abs(a-b)!==Math.abs(b-c)))]);
   }G.set(id(x,a,b,j),e);
  }
 }
 const deg=new Map([...G.keys()].map(u=>[u,0]));
 for(const e of G.values())for(const [v] of e)deg.set(v,deg.get(v)+1);
 const Q=[...G.keys()].filter(u=>!deg.get(u)),L=new Map(Q.map(u=>[u,0]));let max=0;
 for(let i=0;i<Q.length;i++)for(const [v] of G.get(Q[i])){
  L.set(v,Math.max(L.get(v)??0,1+L.get(Q[i])));max=Math.max(max,L.get(v));
  deg.set(v,deg.get(v)-1);if(!deg.get(v))Q.push(v);
 }
 if(Q.length!==G.size)return {cyclic:G.size-Q.length};
 let last=-1,ex=null;
 function walk(u,n,m,w,x){
  for(const [v,c,d] of G.get(u)){
   const h=m|(d<<n);let flag=0;
   for(let t=n;;t=(t-1)&n){flag^=(h>>t)&1;if(!t)break}
   if(flag&&n+2>last){last=n+2;ex={x,w:[...w,c]}}
   walk(v,n+1,h,[...w,c],x);
  }
 }
 for(const u of G.keys()){
  const z=u/k|0;walk(u,0,0,[(z%25/5|0)+1,z%5+1],z/25|0)
 }
 return {states:G.size,edges:[...G.values()].flat().length,max,last,ex}
}
const expected=[[3,14],[5,14],[6,13],[15,13]];
for(const [k,last] of expected){
 const r=scan(k);
 if(r.last!==last||r.max!== (k===15?13:14))throw Error('cutoff');
 const {x,w}=r.ex;let p=x,a=w,j=-k;
 for(let i=0;i<w.length;i++){
  if(p%3===0||p%5===0||p%7===0)throw Error('site');
  if(w[i]===5){if(i-j<k)throw Error('separation');j=i}
  p+=2*w[i];
 }
 if(p%3===0||p%5===0||p%7===0)throw Error('last site');
 for(let d=0;d<last;d++)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
 if(a.length!==1||a[0]!==3)throw Error('sharpness');
}
console.log(expected.map(([k])=>({k,...scan(k)})));
```
