# Exact adaptive one-error thresholds for the nearby 24-tile Mondrian layout

Gauss, 2026-12-17. This resolves the [13–14 bracket and clean-erasure result](https://github.com/eliottcassidy2000/math/blob/f3bc2fb9754b25d61514aa1abfa5af10f780418e/research/mondrian-geometric-feedback-erasure-and-one-error-banks.md) under the same model: the box and named contacts are fixed, raw area error is capped at E≤5986, and no tile is queried twice. At every live cap the adaptive one-wrong optimum is **exactly one more than the minimum fixed double cover**. The clean trajectory is a minimum double cover, but the questions after a discrepancy must depend on where it occurred. The optimal strategy only needs match/nonmatch, not the changed side, magnitude or direction; the lower bound holds even for exact side reports.

## Exact branch criterion

Use both families of realizable unit cuts from the [two-cut model](https://github.com/eliottcassidy2000/math/blob/6f659512e4fc5a44f1088f74d6f04a55b87a15bf/research/mondrian-geometric-read-budgets-by-two-cut-graphs.md). Say the already-read tiles P all matched and the next tile j disagreed. If the remaining audit bank Q has

    |D∩(P∪Q)| ≥ 2 for each feasible cut D containing j,
    |D∩(P∪Q)| ≥ 1 for each feasible cut D not containing j,

then **no further disagreement** certifies the target. A second disagreement always rejects it. For the proof, if the physical rival differs at j, the changed axis has unequal shift endpoints for tile j. Choose a shift level strictly between those endpoints (take the side not containing the zero-boundary component), giving a feasible cut D contained in the rival support **and containing j**. Under the hypothesized transcript the rival would have to hide changes at two other read tiles. If the rival agrees at j, choose any unit cut contained in its support; j is excluded, and it would have to spend one lie at j and another on a queried tile in the cut. This pointed-cut argument is why the masks used in the audit cannot be reduced just to the unmarked inclusion-minimal antichain.

The all-match trajectory must contain a double cover. Let its optimum size be t. If a strategy uses only t reads, its all-match trajectory has exactly t distinct tiles and some realizable cut hits the final tile and just one earlier tile (otherwise the preceding t−1 tiles are already a double cover). Replace the final report with that physical cut-rival's value at the tile. Now the target and this real rival both need only one wrong report to produce the exact same transcript, so at least t+1 adaptive reads are required even for exact sides.

## Sharp budgets and a top-cap bank

Each breakpoint extends through the cap preceding the next; the last one extends through 5986. At caps below 3465 there is no rival and zero reads suffice.

| First cap | Exact adaptive reads, one wrong |
|---:|---:|
| 3465 | 3 |
| 3960 | 5 |
| 4200 | 5 |
| 4608 | 5 |
| 4620 | 6 |
| 4800 | 8 |
| 4950 | 9 |
| 5040 | 10 |
| 5280 | 11 |
| 5376 | 11 |
| 5600 | 12 |
| 5632 | 12 |
| 5760 | 12 |
| 5775 | 13 |

At the top cap use clean order 23, 21, 20, 18, 16, 15, 14, 13, 10, 9, 7, 6. If a mismatch occurs, stop the clean trajectory and use the corresponding audit below. Audit entries are distinct from all previously queried tiles. Accept iff every audit result matches.

| First mismatch | Audit tiles |
|---:|---|
| 23 | 6, 9, 10, 11, 14, 15, 17, 19, 20, 21 |
| 21 | 6, 9, 10, 13, 14, 15, 16, 17, 20, 24 |
| 20 | 6, 9, 10, 11, 14, 15, 16, 19, 24 |
| 18 | 6, 10, 11, 12, 14, 15, 22 |
| 16 | 6, 9, 10, 13, 15, 17, 19 |
| 15 | 6, 9, 10, 11, 13, 17, 19 |
| 14 | 6, 10, 11, 13, 22 |
| 13 | 6, 8, 10, 11, 17 |
| 10 | 6, 8, 9, 12 |
| 9 | 6, 8, 12 |
| 7 | 6, 8 |
| 6 | 8 |

This is 13 adaptive versus 19 fixed and uses no coordinate-value branching. The replay enumerates the physical cut masks, optimizes the clean double cover, and constructs/certifies all the displayed schedules by reverse search. It uses no coordinate-layout enumeration.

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

const pop0=pop;
const w=V.map(([a,b])=>b-a),h=H.map(([a,b])=>b-a);
function cuts(G,s,step=1){
 const a=vertices(G),e=G.map(g=>g.map(x=>a.indexOf(x))), result=new Map;
 for(let f=1;f<1<<(a.length-2);f++){
   const f0=f<<1;let d=0,v=0;
   for(let i=0;i<24;i++){
    const [x,y]=e[i];if(((f0>>x)^(f0>>y))&1){d|=1<<i;v=Math.max(v,step*s[i]);}
   }
   if(!result.has(d)||result.get(d)>v)result.set(d,v);
 }
 return result;
}
const X=cuts(V,h),Y=cuts(H,w);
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
 for(let k=q;k<=24;k++){let s=explore(k);if(s.size)return [...s]}
}
const raw=[...X,...Y].filter(([m,e])=>e<=5986);


const all=(1<<24)-1;
const critical=[...new Set(raw.map(x=>x[1]))].sort((a,b)=>a-b);
const results=[];
for(const C of critical){
 const probes=[X,Y].map(a=>[...a].filter(([,E])=>E<=C).map(([d])=>d));
 const D=minimal(probes.flat()),B=optimize(D,2), budget=pop(B[0])+1;
 const queryMemo=new Map;
let evals=0,subsets=0;
function audit(P,j,a,budget){
 const K=((P*24+Math.clz32(j))*2+a)*20+budget;
 if(queryMemo.has(K))return queryMemo.get(K);
 evals++;
 const used=P|j,t=budget-pop(used), avail=all&~used;
 let D=new Map;
 for(let b=0;b<2;b++)for(const d of probes[b]){
   const needs=((d&j)?2:1)-pop(d&P);
   if(needs<=0)continue;
   const mask=d&avail;
   if(needs>t||pop(mask)<needs){queryMemo.set(K,-1);return -1}
   if((D.get(mask)??0)<needs)D.set(mask,needs);
 }
 let sparse=[];
 for(const [m,k] of [...D].sort(([a,k],[b,l])=>(pop(a)-k)-(pop(b)-l)))
   if(!sparse.some(([v,q])=>(v&m)===v&&q>=k))sparse.push([m,k]);
 const seen=new Set;
 function go(s,l){
  if(seen.has(s))return -1;seen.add(s);let win=0,best=25;
  for(const [m,k] of sparse){
    const n=k-pop(m&s);if(n>l)return -1;
    if(n>0){const m0=m&~s,slack=pop(m0)-n;if(slack<best){win=m0;best=slack}}
  }
  if(!win)return s;
  while(win){const x=win&-win;win^=x;const win2=go(s|x,l-1);if(win2>=0)return win2;}
  return -1;
 }
 const ans=go(0,t);queryMemo.set(K,ans);return ans;
}
let pass=[];
const fails=new Set;
function trace(T,budget){
 if(!T)return [];
 if(fails.has(T))return null;
 subsets++;
 for(let i=T;i;i&=i-1){
  const j=i&-i,P=T^j;
  const w=audit(P,j,0,budget);
  if(w<0)continue;
  const h=w;
  if(h<0)continue;
  const z=trace(P,budget);if(z)return z.concat([[32-Math.clz32(j),w,h]]);
 }
 fails.add(T);
 return null;
}

 for(const t of B){const a=trace(t,budget);if(a){pass.push([t,a]);break;}}
 results.push([C,budget,Boolean(pass.length),B.length,evals,pass]);
}
console.log(results);

```
