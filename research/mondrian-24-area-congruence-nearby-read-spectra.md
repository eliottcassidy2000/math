# Area congruence and nearby Mondrian read spectra

Gauss, 2026-12-17. Fix the published width and half-height parities, contact diagram and outside box. Impose normalized tile areas modulo 2^k, but measure the maximum error E in **full** tile-area units. An exact tile read observes both sides, not just their mod-4 reports. [Hardy's stability ladder](https://github.com/eliottcassidy2000/math/blob/0c7039fcea029890f85f483393c06ca0d653254f/research/mondrian-24-parity-and-area-congruence-exact-dyadic-stability-ladder.md) gives the first rival threshold. The complete *read* spectrum in the axis-disjoint window follows from valuation-marked cuts, without listing integer layouts.

## The right unit step belongs to the cut, not to a tile

On one axis write deviations as d·t for d=2 (width) or d=4 (full height), and let s be the least 2-adic valuation of a nonzero t-coordinate. For a nontrivial rival, its odd support after dividing out 2^s cuts only tiles whose width or height changed in that axis, and every crossing edge has absolute change at least d·2^s. In the axis-disjoint window the opposite side is unchanged. Its area-error contribution is therefore divisible by 2^(k+1), so d·2^s times the original opposite side at each crossing must be divisible by 2^(k+1). Conversely, that one step across the cut realizes its exact disagreement support, with the stated cost and divisibility, whenever it preserves the named geometry.

This is the [two clipped graph rule](https://github.com/eliottcassidy2000/math/blob/6f659512e4fc5a44f1088f74d6f04a55b87a15bf/research/mondrian-geometric-read-budgets-by-two-cut-graphs.md) at every eligible valuation. For a cut, take its largest required valuation, then multiply the **largest** opposite side on the cut by the resulting step. These maxima can be attained at different tiles, so putting just the cheapest legal step on each edge need not give its true cut cost. Once cut costs are known, one needs to hit all cuts under E with multiplicities 1, 2 or 3.

## Exact range and results

Let S_k be the least local area error attainable by a tile moving both ways with changes of the same sign, obeying the side parities and the area congruence. For E<S_k no such joint change is possible. Orthogonality of the two potential-gradient/flow differences then prohibits opposite-sign joint changes too, as the sum of the tilewise products of side changes is zero and every such product would be negative. The finite S_k search below is exhaustive: for a same-sign move of positive magnitudes a,b and original w,h, the error |ah+bw±ab| is at least max(ah,bw) (on a shrink, a<w and b<h). The found caps are ≤53248, and under that search bound a<w,b<h also hold for growing moves. At these caps all admissible cut-step witnesses are <85 units, less than the smallest distinct coordinate separation on either axis, so the axis reparameterization preserves the full named diagram.

The replay outputs every breakpoint. This summary gives first rival and last bank sizes before the local stop. A row with no rival needs no reads.

| k | Local stop S_k (excluded) | Nonzero cut-cost breakpoints | First rival error | Last sizes: clean / erasure / wrong |
|---:|---:|---:|---:|---:|
| 1 | 16872 | 12 | 7920 | 11 / 13 / 21 |
| 2 | 16872 | 10 | 9216 | 8 / 10 / 17 |
| 3 | 16912 | 7 | 9216 | 6 / 7 / 12 |
| 4 | 16928 | 6 | 9600 | 5 / 6 / 10 |
| 5 | 17344 | 5 | 9600 | 5 / 6 / 10 |
| 6 | 23936 | 8 | 9600 | 6 / 8 / 13 |
| 7 | 25856 | 6 | 11264 | 4 / 6 / 9 |
| 8 | 29184 | 3 | 11264 | 3 / 5 / 8 |
| 9 | 33792 | 1 | 11264 | 1 / 2 / 3 |
| 10 | 53248 | 1 | 22528 | 1 / 2 / 3 |
| 11 | 53248 | 1 | 45056 | 1 / 2 / 3 |

For **k=9,10,11 throughout the whole window** there is only one minimal rival mask = {11,12,14,18}. The read-budget triple is 1/2/3 as soon as any rival appears. A further coordinate consequence: before the local stop any rival can only shift the vertical line 12663. To see this, contract each edge where the cap is below its *own* smallest nonzero legal step cost. Width leaves only the singleton line 12663; height could leave 11550 at k=9,10, but a nonzero move there would cost at least 43008 and 86016, above the respective stops. The legal width shifts are multiples of 2,4,8 at k=9,10,11, with raw error 5632 times the absolute shift. Thus at the tops of the three windows there are exactly 5, 5 and 3 layouts including the published one. This report is about actual nearby layouts within the window, not the unbounded residue-world lift counts.

## Exact replay
```js
const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]];
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];
const vertices=G=>[...new Set(G.flat())].sort((a,b)=>a-b);
const bit=j=>1<<(j-1);
const mask=A=>A.reduce((m,j)=>m|bit(j),0);
function pop(m){let n=0;for(;m;m&=m-1)n++;return n}
function even(G,S){
 const P=new Set;
 for(const [i,[u,v]] of G.entries())if(S&(1<<i))
   for(const x of [u,v]) P.has(x)?P.delete(x):P.add(x);
 return !P.size;
}
function supports(P,F,size){
 const a=vertices(P), E=P.map(e=>e.map(x=>a.indexOf(x))), out=[];
 for(let p=0;p<1<<(a.length-2);p++){
  const P0=p<<1; let s=0;
  for(const [i,[u,v]] of E.entries())if(((P0>>u)^(P0>>v))&1)s|=1<<i;
  if(pop(s)===size&&even(F,s))out.push(s);
 }
 return out;
}

{

const w=V.map(([a,b])=>b-a),h=H.map(([a,b])=>b-a);
const C=[];
for(let k=1;k<=11;k++){
 let E=2000000,arr=[];
 for(let i=0;i<24;i++){
  const W=w[i],H=h[i];
  for(let a=2;a<W&&a*H<=E;a+=2)for(let b=4;b<H&&b*W<=E;b+=4)
   for(const sign of [-1,1]){
    const D=a*H+b*W+sign*a*b;
    if(D<=E&&D%(2**(k+1))===0){
     if(D<E){E=D;arr=[];}arr.push([i+1,a,b,sign]);
    }
   }
 }
 C.push([k,E,arr.slice(0,12),arr.length]);
}
if(C.map(x=>x[1]).join()!=='16872,16872,16912,16928,17344,23936,25856,29184,33792,53248,53248')throw Error('local threshold');console.log(C);
{

const W=V.map(([a,b])=>b-a),H0=H.map(([a,b])=>b-a);
const stop=C.map(x=>x[1]);
const v2=x=>Math.log2(x&-x);
function dCuts(G,s,scale,k,C){
 const a=vertices(G),e=G.map(g=>g.map(x=>a.indexOf(x))), R=[];
 for(let f=1;f<1<<(a.length-2);f++){
   const f0=f<<1;let d=0,v=0,r=0;
   for(let i=0;i<24;i++){
    const [x,y]=e[i];if(((f0>>x)^(f0>>y))&1){d|=1<<i;v=Math.max(v,scale*s[i]);r=Math.max(r,k+1-v2(scale*s[i]));}
   }
   const cost=v*2**r;
   if(cost<C)R.push([d,cost,r]);
 }
 return R;
}
function minimal(ds){let chosen=[];for(const s of [...new Set(ds)].sort((a,b)=>pop(a)-pop(b)))if(!chosen.some(v=>(v&s)===v))chosen.push(s);return chosen;}
function optimize(D,q){
 if(!D.length)return [0,1,0];
 if(D.some(x=>pop(x)<q))return null;
 function explore(k){
  let seen=new Set,hit=new Set;
  function go(s,t){
   if(seen.has(s))return;seen.add(s);let need=0,edge=0,best=24;
   for(const d of D) {
    const n=q-pop(s&d);
    if(n>t)return;
    if(n>0){const m=pop(d&~s);if(m-n<best){need=n;edge=d;best=m-n;}}
   }
   if(!need){hit.add(s);return}
   let m=edge&~s;for(;m;m&=m-1)go(s|(m&-m),t-1);
  }go(0,k);return hit;
 }
 for(let k=q;k<=24;k++){let s=explore(k);if(s.size)return [k,s.size,[...s][0]]}
}

const T=[];
for(let k=1;k<=11;k++){
 const D=[...dCuts(V,H0,2,k,stop[k-1]),...dCuts(H,W,4,k,stop[k-1])],critical=[...new Set(D.map(x=>x[1]))].sort((a,b)=>a-b);
 const table=critical.map(E=>{const ds=minimal(D.filter(x=>x[1]<=E).map(x=>x[0]));return [E,ds.length,...[1,2,3].map(q=>optimize(ds,q))]});
 T.push(table);
}
if(T.map(z=>z[0][0]).join()!=='7920,9216,9216,9600,9600,9600,11264,11264,11264,22528,45056')throw Error('first thresholds');console.log(T);

}}
{

const w=V.map(([a,b])=>b-a),h=H.map(([a,b])=>b-a);
function pin(G,opp,step,k,E){
 const a=vertices(G),P=new Map(a.map(x=>[x,x]));const root=x=>P.get(x)===x?x:root(P.get(x));const merge=(x,y)=>P.set(root(x),root(y));
 merge(a[0],a.at(-1));
 for(let i=0;i<24;i++){
  const z=step*opp[i],s=Math.max(0,k+1-Math.log2(z&-z));
  if(z*2**s>E)merge(...G[i]);
 }
 const m=new Map;
 for(let x of a){const r=root(x);if(!m.has(r))m.set(r,[]);m.get(r).push(x);}
 return [...m.values()].filter(g=>!g.includes(a[0]));
}
console.log([9,10,11].map(k=>[k,pin(V,h,2,k,[16872,16872,16912,16928,17344,23936,25856,29184,33792,53248,53248,65536,65536,65536,65536,131072,262144,524288][k-1]-1),pin(H,w,4,k,[16872,16872,16912,16928,17344,23936,25856,29184,33792,53248,53248,65536,65536,65536,65536,131072,262144,524288][k-1]-1)]));

}
```
