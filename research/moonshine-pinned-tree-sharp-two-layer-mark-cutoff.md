# The sharp two-layer cutoff for distinct pinned tree marks

In the [pinned-tree layer model](https://github.com/eliottcassidy2000/math/blob/59399409c1cdff3c9080ad18d4440c8894b1ae9b/research/weil-wired-prime-power-steiner-layers-and-star-law.md),
put one required unit at each of k distinct vertices of a weighted
tree, with nonnegative edge weights. Allocate total mass P=p^a
integrally, with p prime. At scale p^j, charge an edge when one side
has mass not divisible by p^j. The charge is the same from either
side because p^j divides P. Let S be the subtree spanning the marks.

**Theorem.** If a≥2 and 1≤k≤2p−1, the exact optimum is

```
weight(S) + min weight(F),
```

where F ranges over spanning subforests of S with at most p
components meeting marks. There is an optimum supported on the
top two scales. At k=2p this assertion fails for every p and every
a≥3: an explicit weighted star forces a third scale even in an
optimum. This extends the [closest-pair theorem at p+1 marks](https://github.com/eliottcassidy2000/abstract-structures/blob/38b850d98df9757bee55de9604dbfd657171afa4/research/riemann-pinned-tree-first-steiner-layer-past-prime.md).

## Lower bound and two-layer construction

Every edge of S has a mark on each side, so it pays at the top
scale P. At the next scale P/p delete all the edges of S whose
cut mass is divisible by P/p. The total mass in a component of
the remaining forest (including its off-S branches) is a multiple
of P/p: subtract the outside masses across its boundary from P.
Components with marks therefore number at most p. The next
layer pays at least the stated minimum.

Take a minimizing forest. If it has fewer than min(k,p) marked
components, split a component with two or more marks along an
edge that separates some of those marks. This cannot raise the
weight. Repeat until exactly min(k,p) marked components remain.
Every component then contains at most p marks: for k≥p this
follows from k−(p−1)≤p, and for k≤p every component contains
just one. Allocate one chunk P/p to each marked component,
placing at least P/p² at every mark in the component and putting
the remainder at one of those marks. If fewer than p chunks have
been used, add the unused chunks at any marked vertex. All
used counts are divisible by P/p². At scale P/p every deleted
edge has divisible cut mass, so only edges of the chosen forest
can pay. At lower scales no edge can pay. This matches the
lower bound.

For a practical recurrence, root S and keep in each child subtree
the number of already closed marked components and a bit saying
whether its still-open component contains a mark. Include an
edge by merging the two open components (OR their bits and add
its edge weight); omit it by closing the child's open component
and adding its bit to the count. At the root close the final
component and require at most p. This uses O(|V(S)| min(k,p)^2)
arithmetic operations, without tracking P or its residues.

## Sharp boundary at 2p marks

Take a star with p+1 short spokes of weight 1 and p−1 long spokes
of weight L>p+3, every leaf marked and the center unmarked.
Above the compulsory top cost, an optimum pays exactly p+3,
with p+1 short spokes charged at scale P/p and two short spokes
charged at scale P/p².

For the upper bound put one P/p chunk at each long leaf. Among
the p+1 short leaves, give p−1 leaves P/p² each and divide the
last P/p² chunk between the remaining pair as P/p³ and
(p−1)P/p³. No other charge is incurred. An optimizer therefore
cannot afford to charge a long edge below the top. Every long
leaf consequently requires at least P/p, leaving at most P/p
for all short leaves. In fact the mass on each long leaf is
exactly P/p, since one extra chunk would leave no short mass.
Since all short leaves are positive and at least two of them
exist, each sits strictly below P/p and pays at that scale.
There are p+1 such leaves but enough budget for at most p
positive multiples of P/p². At least one short leaf must pay at
scale P/p², and because total mass is divisible at that scale
and long leaves vanish mod P/p², at least two star spokes
(short) must pay if all the remaining mass is on leaves.
If the center has mass, the following refinement gives the same
bound: suppose exactly one short leaf has nondivisible mass.
The other p short leaves each already need P/p², exhausting
P/p and leaving nothing for that leaf or the center. Thus no
assumption about center mass is needed.

So the best next-layer forest alone costs p+1, but the global
loss contains two more units at a finer scale. At larger depth
that extra cost does not multiply: the split occurs exactly at
one finer scale and all counts are multiples of P/p³. This is
a sharp mark-count threshold, not a claim about arbitrary
multiplicities or about real prime gaps.

## Replay

The following compares direct exhaustive allocation against
the forest formula in 1,552 rooted small tree/mark cases and
checks the obstructing weighted star at p=2 and p=3, at P=p³.

```js
function brute(p,P,par,w,marks){
 const n=par.length,x=Array(n).fill(0);let best=Infinity,minLow=Infinity;
 function rec(i,r){
  if(i===n){if(r)return;let z=x.slice(),c=0,low=0;
   for(let j=n-1;j>0;j--){let t=z[j],s=p;
    while(s<=P){if(t%s){c+=w[j];if(s<P/p)low+=w[j];}s*=p;}
    z[par[j]]+=t;
   }
   if(c<best){best=c;minLow=low;}else if(c===best)minLow=Math.min(minLow,low);
   return;
  }
  const m=(marks>>i)&1;
  if(i===n-1){if(r>=m){x[i]=r;rec(i+1,0);}return;}
  for(let k=m;k<=r;k++){x[i]=k;rec(i+1,r-k);}
 }
 rec(0,P);
 return [best,minLow];
}
function forests(p,par,w,marks){
 const n=par.length;let top=0,second=Infinity;
 for(let j=1;j<n;j++){
  let side=0;
  for(let k=0;k<n;k++)if((marks>>k)&1){
    let t=k;while(t>j)t=par[t];if(t===j)side|=1<<k;
  }
  if(side && side!==marks)top+=w[j];
 }
 for(let H=0;H<(1<<(n-1));H++){
  const root=Array.from({length:n},(_,i)=>i);
  function get(i){while(i!==root[i])i=root[i];return i;}
  let costs=0;
  for(let i=1;i<n;i++)if((H>>(i-1))&1){root[get(i)]=get(par[i]);costs+=w[i];}
  const C=new Set();
  for(let i=0;i<n;i++)if((marks>>i)&1)C.add(get(i));
  if(C.size<=p)second=Math.min(second,costs);
 }
 return top+second;
}
let checks=0;
for(const p of [2,3])for(let n=2;n<=5;n++){
 const par=[-1],w=[0,...Array.from({length:n-1},(_,i)=>1+(i%3))];
 function run(j){
  if(j===n){
   for(let m=1;m<(1<<n);m++)if([...m.toString(2)].filter(c=>c==="1").length<2*p){
     const a=brute(p,p*p,par,w,m)[0],b=forests(p,par,w,m);
     if(a!==b)throw Error(JSON.stringify({p,par,m,a,b}));checks++;
   }
   return;
  }
  for(let j0=0;j0<j;j0++){par[j]=j0;run(j+1);}
 }
 run(1);
}
for(const p of [2,3]){
 const par=[-1,...Array(2*p).fill(0)], w=[0,...Array(p+1).fill(1),...Array(p-1).fill(10)];
 const top=p+1+10*(p-1),m=(1<<(2*p+1))-2;
 const z=brute(p,p**3,par,w,m);
 if(z[0]!==top+p+3 || z[1]!==2)throw Error(JSON.stringify({p,z,top}));
}
console.log(checks);
```
