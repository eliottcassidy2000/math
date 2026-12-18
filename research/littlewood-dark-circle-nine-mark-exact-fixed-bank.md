# Nine marks need sixteen universal fixed circle reads

The [grid criterion](./littlewood-dark-circle-universal-fixed-bank-grid-obstruction.md) yields the exact next size beyond the [eight-mark result](./tournament-clock-unrestricted-fixed-pair-banks-rook-test-seven-eight.md). On nine named marks a fixed bank of 15 chord queries never suffices. A wheel with 16 queries works.

For the lower bound it suffices to consider exactly 15 edges, since adding a query preserves universality. Minimum degree at least 3 is necessary: with degree at most two, place any two query neighbors antipodally and reflect that one site. Thus the only sorted degree profiles are (6,3,3,3,3,3,3,3,3), (5,4,3,3,3,3,3,3,3), and (4,4,4,3,3,3,3,3,3). Symmetry of labels lets us test a fixed ordering of each profile. The counts of graphs in those three tests are **119,420; 288,435; 446,895**, and none is universal.

For each candidate and first grid partition, the crossing edges force all their connected components to be contained in single columns. Using precisely these components is optimal for finding an ambiguity: splitting is impossible and merging only increases cell occupancy. Thus one only checks that there are at least two components and no row contributes three vertices to one component. An optional quick rejection catches an edge between two degree-three vertices with no common neighbor: the row containing them has crossing components of at most two leaves each.

For the upper bound, query the star about one anchor and a cycle on the other eight. Nonantipodal marks each have a left/right sign relative to the anchor. A cycle edge between two such marks reveals their relative sign: the distance for equal signs differs from that for opposite signs unless at least one is the antipode (or coincides with the anchor). Remove the possible antipode from the cycle; the remaining comparisons stay connected. All signs are recovered up to reversal. This is the fixed worst-case oracle count for arbitrary distinct labeled positions, not a noisy reconstruction bound.

```js
function solve(n,dg){
 const d=dg.slice(),adj=Array(n).fill(0),part=[];
 function bits(r){if(r.length===n){let k=Math.max(...r)+1;if(k>1)part.push(r.slice());return;}let m=Math.max(...r)+1;for(let c=0;c<=m;c++)bits([...r,c]);}bits([0]);
 const low=dg.map((x,i)=>x===3?i:-1).filter(x=>x>=0);
 let count=0,tested=0,good=0,eg=null;
 function isbad(){
  for(let i of low)for(let j of low)if(i<j&&(adj[i]>>j&1)&&!(adj[i]&adj[j]))return true;
  for(const p of part){
   let V=(1<<n)-1,good=true,comps=0,C=new Uint8Array(n);
   while(V&&good){comps++;let Q=V&-V;V^=Q;C.fill(0);while(Q){let b=Q&-Q,i=31-Math.clz32(b);Q^=b;if(++C[p[i]]>=3){good=false;break;}let w=adj[i]&V;while(w){let l=w&-w,j=31-Math.clz32(l);w^=l;if(p[i]!==p[j]){Q|=l;V^=l;}}}}
   if(good&&comps>1)return true;
  }return false;
 }
 function rec(i) {
  if(i===n){count++;if(!isbad()){good++;eg=adj.slice();}return;}
  if(d[i]<0||d[i]>n-1-i)return;
  function row(j,k){
    if(k===0){rec(i+1);return;}
    for(let h=j;h<=n-k;h++){if(d[h]<1)continue;adj[i]|=1<<h;adj[h]|=1<<i;d[h]--;row(h+1,k-1);d[h]++;adj[h]^=1<<i;adj[i]^=1<<h;}
  }
  row(i+1,d[i]);
 }
 rec(0);return {dg,count,good,eg};
}
for(const [H,want] of [[[6],119420],[[5,4],288435],[[4,4,4],446895]]){
 const a=solve(9,H.concat(Array(9-H.length).fill(3)));
 if(a.count!==want||a.good)throw Error(JSON.stringify(a));
 console.log(a);
}
```
