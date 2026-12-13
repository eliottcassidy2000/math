# Cyclic doily repairs have 24 forbidden triples and 1,392 frozen sectors

Delete a named old triangle from KG(6,2). A trade inserts edges only from the original nonedges; every present edge must have one or two pages, and in the marked model every triangle is required to be cyclic under one orientation. This is a finite theorem about this host, not an asymptotic Erdős #600 result.

**Start with the atlas:** the [cyclic payoff card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/doily-three-deletion-cyclic-vs-unmarked-payoff.md) gives the 46-edge marked ceiling; the [unmarked reconfiguration card](https://github.com/eliottcassidy2000/abstract-structures/commit/7446035b73cb258ad5d2f6642a73c03d5d9b11ca) studies swaps without arrows. [Cauchy's conflict graph](https://github.com/eliottcassidy2000/math/commit/61fc18433e36b7903f9919d8fa2b1a23bd2aabcc) identifies the unmarked choices with independent sets on 24 vertices. The new results ask which independent sets can carry arrows and whether an arrow assignment may remain fixed during reconfiguration.

1. In addition to the ordinary pair conflicts, there are exactly **24 minimal orientation conflicts, all triples in one orbit**. With deleted duads 12,34,56 the orbit representative is {12–13, 12–14, 25–56}. The marked count by number of insertions is 1,24,180,440,156,0,0. In particular every pair test misses the orientation obstruction.
2. At the strict profit threshold of four insertions, **all 156 marked boards are connected by one-for-one swaps** if one can choose the orientation anew after each swap. If instead the arrows on the surviving old host are held fixed, the fully oriented repair states fall into **1,392 components**: 912 singletons, 432 pairs, 48 triples. Each old-arrow assignment that admits any profit gives exactly one component and at most three boards. There are 1,920 fully oriented profitable repair states. Orientations of absent edges are not part of a state.

## Why the second test is different

After deleting the old triangle, the 42 surviving old edges belong to 14 edge-disjoint triangles. To orient the old graph cyclically, independently choose a sign on each triangle. Every eligible new edge xy already has two surviving old witnesses. Each potential triangle xyw requires the two old edges incident to w to point in opposite directions at w and then forces the direction of xy. The two witnesses must force the same direction. These are three XOR tests on four distinct old triangles. Distinctness follows because two consecutive old edges in the same old triangle would imply either xy was present or the two witnesses were adjacent; neither is possible in this host. Thus once old signs are fixed, every accepted new edge has a unique orientation, and this acceptance can be tested independently of all other new edges. The unmarked conflict graph already prevents any triangle using two new edges. Consequently the marked family is the union, over the 2^14 sign choices, of independent-set families on the subsets of accepted insertion candidates.

This identity gives an exact exhaustive test both for minimal forbidden sets and for swap components. If signs are frozen, compatible vertices of the swap graph agree automatically on every retained new edge as well, since its direction is forced. One cannot reach a different sign sector by an insertion swap.

## Exact replay (Node.js)

```js
const V=[];for(let i=1;i<=6;i++)for(let j=i+1;j<=6;j++)V.push(String(10*i+j));
const A=Array(15).fill(0),E=[],N=[],pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const index=x=>V.indexOf(x),flip=([i,j])=>{A[i]^=1<<j;A[j]^=1<<i;};
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)
 if([...V[i]].some(x=>V[j].includes(x)))N.push([i,j]);else{E.push([i,j]);flip([i,j]);}
for(const [u,v] of [['12','34'],['12','56'],['34','56']])flip([index(u),index(v)]);
const T=[],edge=new Map(),key=(u,v)=>15*Math.min(u,v)+Math.max(u,v);
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)if(A[i]>>j&1)
 for(let k=j+1;k<15;k++)if((A[i]&A[j])>>k&1){
 const z=T.length;T.push([i,j,k]);for(const [u,v,b] of [[i,j,0],[j,k,0],[i,k,1]])edge.set(key(u,v),[z,b]);}
const C=N.filter(([i,j])=>pc(A[i]&A[j])===2), conflict=C.map(()=>0);
for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++){
 flip(C[i]);flip(C[j]);
 if([...E,C[i],C[j]].some(([x,y])=>(A[x]>>y&1)&&pc(A[x]&A[y])>2)){
  conflict[i]|=1<<j;conflict[j]|=1<<i;
 }flip(C[i]);flip(C[j]);
}
const W=C.map(([u,v])=>Array.from({length:15},(_,w)=>w).filter(w=>(A[u]&A[v])>>w&1)
 .map(w=>[...edge.get(key(u,w)),+(u>w),...edge.get(key(v,w)),+(v>w)]));
if(T.length!==14||C.length!==24||W.some(a=>new Set(a.flatMap(row=>[row[0],row[3]])).size!==4))throw Error('missing old signs');
const independent=[];
function walk(m,r){independent.push(m);while(r){const b=r&-r;r^=b;walk(m|b,r&~conflict[31-Math.clz32(b)]);}}
walk(0,(1<<24)-1);
const four=independent.filter(m=>pc(m)===4), good=new Set(),frozen=[0,0,0,0];
function components(masks){
 const S=new Set(masks);let count=0;for(const x of masks)if(S.delete(x)){
  count++;const q=[x];for(const y of q)for(const z of S)if(pc(y^z)===2){S.delete(z);q.push(z);}
 }return count;
}
for(let s=0;s<(1<<T.length);s++){
 let accepted=0;
 W.forEach(([a,b],j)=>{
  const read=([x,y,z,u,v,w])=>[((s>>x)&1)^y^z,((s>>u)&1)^v^w];
  const [p,q]=read(a),[r,t]=read(b);if(p!==q&&r!==t&&p===r)accepted|=1<<j;
 });
 for(const m of independent)if((m&accepted)===m)good.add(m);
 const profit=four.filter(m=>(m&accepted)===m);
 if(profit.length>3||components(profit)!==+(profit.length>0))throw Error('wrong frozen components');
 frozen[profit.length]++;
}
const hist=Array(7).fill(0);for(const m of good)hist[pc(m)]++;
const min=independent.filter(m=>!good.has(m)&&C.every((_,j)=>!(m>>j&1)||good.has(m^1<<j)));
if(hist.join()!=='1,24,180,440,156,0,0'||frozen.join()!=='14992,912,432,48'||
   min.length!==24||min.some(m=>pc(m)!==3)||components(four.filter(m=>good.has(m)))!==1)throw Error('wrong totals');
const id=(u,v)=>C.findIndex(([a,b])=>(u===V[a]&&v===V[b])||(u===V[b]&&v===V[a]));
const rep=(1<<id('12','13'))|(1<<id('12','14'))|(1<<id('25','56')),orb=new Set();
function perms(a,p=[]){if(a.length){for(const x of a)perms(a.filter(y=>y!==x),[...p,x]);return;}
 const image=w=>String(w).split('').map(x=>p[Number(x)-1]).sort().join('');
 if(!['12','34','56'].every(w=>['12','34','56'].includes(image(w))))return;
 let n=0;C.forEach(([a,b],i)=>{if(rep>>i&1)n|=1<<id(image(V[a]),image(V[b]));});orb.add(n);
}
perms([1,2,3,4,5,6]);if(orb.size!==24||min.some(m=>!orb.has(m)))throw Error('wrong obstruction orbit');
```

The 156-board connectivity forgets all arrow assignments. The 1,392 sectors keep actual directions, not just the geometric fiber identity or determinant mark. A move allowed to reverse old arrows would be a different reconfiguration problem.

## Six banks are necessary and sufficient with cyclic marks

The [unmarked four-bank partition](https://github.com/eliottcassidy2000/math/commit/e7c7d878c1bdccf201c845d7739233a1561720ea) allows six candidates per bank. Requiring each bank's augmented host to be cyclic lowers its capacity to four, so partitioning the 24 candidates requires at least six banks. Here is an exact six-bank witness, one bank per row:
```
12–13, 12–14, 13–34, 15–56
12–15, 12–16, 14–34, 16–56
12–23, 12–24, 23–34, 25–56
12–25, 12–26, 24–34, 26–56
34–35, 34–36, 35–56, 45–56
34–45, 34–46, 36–56, 46–56
```
There are exactly 1,256 such partitions with unnamed banks. Append this to the replay to check the count. At each node the first remaining port forces a unique bank of any fixed partition to be taken next, so there is no factorial overcount. The banks need not carry a common old orientation. In fact all six require different old orientation assignments: two disjoint four-port masks would need at least four swaps to join, whereas boards in one frozen sign sector are connected and number at most three.

```js
const options=C.map((_,i)=>four.filter(m=>good.has(m)&&(m>>i&1)));
function count(r){if(!r)return 1;let n=0;for(const m of options[31-Math.clz32(r&-r)])
 if((m&r)===m)n+=count(m^r);return n;}
if(count((1<<24)-1)!==1256)throw Error('wrong bank count');
```
