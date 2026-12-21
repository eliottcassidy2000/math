# Known-support cubic gauge reads: exact budgets at distance five and six

[Shannon's product law](https://github.com/eliottcassidy2000/math/blob/04d16050ba275bcf61eb6aca68e4b88f937ac75c/research/shannon-six-name-cubic-gauge-product-read-budgets.md) separates the 840 normalized gauge labels into a 2-factor of K6 and a pentagon of K5. For a fixed physical bank the two factor budgets add: varying the other factor cannot help distinguish a given factor. Copies of a logical query may be used up to four times for K6 and six times for K5, with no physical reread.

With known support and normalized pole sign, the exact counts are:

| Required distance | K6 factor | K5 factor | Total |
|---:|---:|---:|---:|
| 5 (two wrong reports) | 23 | 14 | **37** |
| 6 (two wrong, one erased) | 24 | 16 | **40** |

Each factor bank below uses at most two physical copies per logical edge. The lower bounds nevertheless allow every available copy.

## Lower bound mechanism

A weighted read bank is a nonnegative integer weight on each edge. For every symmetric difference of two factor states the total weight must be at least D. It suffices to keep the inclusion-minimal differences; the replay constructs them directly from the 12 and 70 states. Every directed-free four-cycle edge set occurs as a difference in both factor catalogs, and all have equal per-edge multiplicity, so averaging those constraints requires total weight at least ceil(D·binom(n,2)/4).

Any weighted K6 solution restricts on deleting a vertex to a valid K5 solution with the same D. In fact a pentagon state on five labels can be extended into a 2-factor on six by subdividing a common edge, but there is an even simpler proof for the difference constraints here: the replay verifies that *every inclusion-minimal K5 difference*, embedded on the five labels, is itself a K6 difference. Relabeling handles any deletion. This makes a maximum-degree vertex an efficient way to exhaust possible deficits.

- At D=5, the K5 average gives 13 and direct enumeration excludes that budget. A 14-read witness exists. Hence a K6 bank of cost q must have every vertex degree ≤q−14. Summing degrees yields q≥21. For q=21 or 22 a maximum-degree vertex has degree exactly 7 or 8, respectively, and in either case removing it leaves an optimal 14-read K5 bank. There are just **15** such labeled K5 banks under physical multiplicities. The replay tests all possible multiplicities in the missing star for each of those cases; none works. The 23-read K6 witness below works.
- At D=6, the K5 average gives 15 and the replay excludes that budget. A 16-read witness exists. The same restriction and degree sum imply q≥24 on K6. A 24-read witness exists.

## Exact replay

Edge coordinates are lexicographic. The finite check enumerates only weighted K5 solutions and the two remaining K6 star problems, not arbitrary weighted K6 networks.

```js
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function atlas(n){
  let E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
  let C=[];
  for(let s=0;s<1<<E.length;s++)if(pc(s)===n){
    let d=Array(n).fill(0);E.forEach(([i,j],k)=>{if(s>>k&1){d[i]++;d[j]++;}});
    if(d.every(x=>x===2))C.push(s);
  }
  let all=new Set(C.flatMap((x,i)=>C.slice(i+1).map(y=>x^y))),small=[];
  for(let s of [...all].sort((x,y)=>pc(x)-pc(y)))if(!small.some(t=>(s&t)===t))small.push(s);
  return {E,C,all,small};
}
const A=atlas(5),B=atlas(6),embed=A.E.map(([i,j])=>B.E.findIndex(([x,y])=>x===i&&y===j));
const star=Array.from({length:5},(_,i)=>B.E.findIndex(([x,y])=>x===i&&y===5));
for(const s of A.small){
  let z=embed.reduce((a,b,i)=>a|(((s>>i)&1)<<b),0);
  if(!B.all.has(z))throw Error('restriction');
}
function check(A,w,D){
  return A.small.every(s=>w.reduce((a,x,i)=>a+(((s>>i)&1)?x:0),0)>=D);
}
function gen(n,q,cap,visit,w=[]){
  if(n===0){if(q===0)visit(w);return;}
  for(let v=Math.max(0,q-cap*(n-1));v<=Math.min(cap,q);v++)
    gen(n-1,q-v,cap,visit,[...w,v]);
}
for(const [D,base,w5,w6] of [
  [5,14,[2,2,1,1,1,2,1,2,1,1],[1,1,1,1,1,1,2,2,2,2,2,2,1,2,2]],
  [6,16,[2,2,2,1,2,2,1,2,1,1],[1,1,2,2,2,1,2,2,2,2,2,2,1,1,1]]
]){
  let ok=false;
  gen(10,base-1,6,w=>{if(check(A,w,D))ok=true;});
  if(ok||!check(A,w5,D)||!check(B,w6,D))throw Error('witness or lower bound');
  if(D===5){
    let count=0;
    gen(10,base,6,w=>{if(!check(A,w,D))return;count++;
      for(let q of [7,8])gen(5,q,4,v=>{
        let z=Array(15).fill(0);embed.forEach((j,i)=>z[j]=w[i]);
        star.forEach((j,i)=>z[j]=v[i]);
        if(Math.max(...z)<=4&&check(B,z,D))throw Error('cheaper K6 bank');
      });
    });
    if(count!==15)throw Error('K5 census');
  }
}
```

Padding a shorter feasible bank cannot reduce its distances, so excluding the last lower candidate at K5 excludes all smaller counts. The witnesses and lower bounds concern fixed banks only and do not assume that the essential support is unknown.
