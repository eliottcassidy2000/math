# Four adaptive quartets recover the six-name tree

[Five fixed reads are necessary](https://github.com/eliottcassidy2000/absolute-shtuka/blob/99b01df608dd22d427ad579336103be39c5c1613/sources/split-witt-six-mark-clean-and-erasure-optimal-banks.md) for recovering the six-name split tree, although the [three-read matching menu](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a068682631b75b2be80ccf933bcfff48d97e3806/sources/frobenius-witt-six-mark-three-quartet-proxy.md) already gives its exponential charge and forest proxy. If the fourth read can depend on the first three, the sharp clean budget for the full named tree is **four** (lower bound at p≥6). There is an especially small control policy: the fourth read depends only on the three reported pairings, not their depths.

## Policy

Label names 0,…,5. Describe a quartet by the *complementary pair*. First read the three complementary pairs 01,23,45 in that order. For a sorted quartet (a,b,c,d), encode a zero depth by 0, or write 1,2,3 according as a is paired with b,c,d. Read complementary pair 02 next, **except** on the four triples of signs 003, 113, 233, 323; on those read complementary pair 03. Recover the named positive split lengths by solving the resulting four equations in each compatible split type, accepting the unique positive solution with the reported pairings. Zero-length edges are omitted from a type. No query is repeated.

Thus the bank needs only one binary branch after the fixed three reads. This sharpens the fixed/reversible distinction in the [single-anchor triangle bank](https://github.com/eliottcassidy2000/math/blob/6e9bc985b9012bdfa91b9fdd00923cab42e43f60/research/weil-single-anchor-quartet-optimal-clean-and-six-fault-banks.md) and complements the [adaptive common-anchor erasure model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/494b7af8d6fd64e31912f468dd34eac0d63fc13a/sources/split-witt-six-name-adaptive-anchor-erasures.md); it changes which complementary pair is chosen, so there is no restriction to a common anchor.

## Exact certificate for arbitrary positive depths

There are 25 nontrivial splits, up to interchanging sides. A type is a compatible subset: for any two chosen sides, one of their four intersections with the other sides is empty. There are 236 types including the star. For a quartet, all contributing splits of a type induce the same pairing, and the depth is the sum of their edge lengths. Group the types by the first three pairings. All 64 sign patterns occur, and the largest group has 16 types.

For the chosen fourth report, test each type's length matrix for full column rank. For every pair of distinct types in the group, either the fourth pairing differs, or a collision would require a vector **strictly positive in every component** in the nullspace of the signed difference matrix. Its first block of columns is the length matrix of one type and the second block is the negative length matrix of the other. The replay rules these collisions out exactly, not by depth sampling. To see the criterion, the nullspace intersected with the nonnegative orthant is a pointed polyhedral cone. A strictly positive vector exists iff the union of supports of its extreme rays covers every column index. On a support of size k, an extreme ray occurs precisely when the restricted matrix has rank k−1 and its one-dimensional kernel is strictly positive after choosing sign. It therefore has support size at most row count plus one. Signed maximal minors of any k−1 independent rows generate the candidate; check it against *all* rows. These are tiny integer determinants, which the replay evaluates exactly. The result works for arbitrary real depths and hence for integral depths.

## Three cannot suffice, even with arbitrary adaptive switching

Give every edge of each of the 236 types unit length; all these trees are realized over Q_p for p≥6 using distinct residues for siblings and one digit step per internal edge, starting at a root. A decision state is the subset of unit trees consistent with earlier reads. A read succeeds at remaining budget r iff every answer class can be solved in r−1 more reads. Iterate over all 15 physical quartets; constant reads need not be used. For budget three the exact minimax recursion fails on the full family (155 memoized nonterminal states in this implementation). Re-reading a quartet cannot help in this clean model, and ignoring the unit restriction cannot make the lower bound weaker. By contrast the upper policy prices all depths. One **flagged erasure** takes exactly five adaptive reads: a first erased read leaves a clean four-read lower bound, and replaying an erased quartet once in the four-step policy gives the upper bound **if repeats of erased reads are allowed**. No-repetition erasure budget for this unrestricted policy is not claimed here.

```js
const E=[],Q=[],pc=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){E.push([i,j]);Q.push(Array.from({length:6},(_,k)=>k).filter(k=>k!==i&&k!==j));}
const S=[];for(let s=1;s<32;s++)if(pc(s)>=2&&pc(s)<=4)S.push(s);
const comp=(a,b)=>[a&b,a&~b,~a&b,~a&~b&63].includes(0);
const term=S.map(m=>Q.map(q=>pc(m&q.reduce((x,j)=>x|(1<<j),0))!==2?0:[1,2,3].find(k=>(m>>q[0]&1)===(m>>q[k]&1))));
const types=[];
function enumerate(s,t){const signs=Q.map((_,j)=>{const d=[...new Set(t.map(i=>term[i][j]).filter(Boolean))];if(d.length>1)throw Error("incompatible");return d[0]||0;});types.push({t,signs,ones:Q.map((_,j)=>t.map(i=>+(term[i][j]!==0)))});for(let i=s;i<S.length;i++)if(t.every(j=>comp(S[i],S[j])))enumerate(i+1,[...t,i]);}
enumerate(0,[]);
const head=[0,9,14], groups=new Map();
for(const t of types){const k=head.map(i=>t.signs[i]).join("");if(!groups.has(k))groups.set(k,[]);groups.get(k).push(t);}
const det=A=>A.length===0?1:A[0].reduce((s,x,j)=>s+(j%2?-1:1)*x*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j))),0);
const masks=(n,k)=>Array.from({length:1<<n},(_,m)=>m).filter(m=>pc(m)===k);
const inds=(n,m)=>Array.from({length:n},(_,j)=>j).filter(j=>m>>j&1);
function allPositive(A){
 const n=A[0].length,M=A.length;if(n===0)return true;
 let cover=0;
 for(let k=1;k<=Math.min(n,M+1);k++)for(const cm of masks(n,k)){
  const C=inds(n,cm),B=A.map(r=>C.map(j=>r[j]));
  for(const rm of masks(M,k-1)){
   const mat=inds(M,rm).map(i=>B[i]), z=C.map((_,j)=>(j%2?-1:1)*det(mat.map(r=>r.filter((_,l)=>l!==j))));
   if(z.every(x=>x>0)||z.every(x=>x<0))if(B.every(row=>row.reduce((s,x,i)=>s+x*z[i],0)===0)){cover|=cm;break;}
  }
 }
 return cover===(1<<n)-1;
}
function fullRank(A,n){return n===0||masks(A.length,n).some(m=>det(inds(A.length,m).map(j=>A[j]))!==0);}
const choices={}, stats={patterns:groups.size,types:types.length,worst:Math.max(...[...groups.values()].map(x=>x.length))};
for(const [key,ts] of groups){let good=[];for(let z=0;z<15;z++){if(head.includes(z))continue;const R=[...head,z];if(ts.some(t=>!fullRank(R.map(j=>t.ones[j]),t.t.length)))continue;
 let fail=false;for(let i=0;i<ts.length;i++)for(let j=0;j<i;j++){const a=ts[i],b=ts[j];if(a.signs[z]!==b.signs[z])continue;const A=R.map(j=>[...a.ones[j],...b.ones[j].map(x=>-x)]);if(allPositive(A))fail=true;}if(!fail)good.push(z);}
 if(!good.length)throw Error("no adaptive choice "+key);
 choices[key]=good;
}
const exceptional=new Set(["003","113","233","323"]);
if(types.length!==236||groups.size!==64||[...groups.keys()].some(k=>!choices[k].includes(exceptional.has(k)?2:1)))
 throw Error("four-read policy");
function finite(max){
 const W=[];for(const s of types){function fill(a){if(a.length===s.t.length){W.push(s.ones.map((r,j)=>{let z=r.reduce((v,x,i)=>v+x*a[i],0);return z?8*s.signs[j]+z:0;}));return;}for(let k=1;k<=max;k++)fill([...a,k]);}fill([]);}
 const state=Array.from({length:W.length},(_,i)=>i), memo=new Map();
 function win(ids,depth){
   if(ids.length<=1)return true;if(depth===0)return false;
   const key=depth+":"+ids.join(",");
   if(memo.has(key))return memo.get(key);
   for(let j=0;j<15;j++){
    const groups=new Map();for(const i of ids){const x=W[i][j];if(!groups.has(x))groups.set(x,[]);groups.get(x).push(i);}
    if(groups.size>1&&[...groups.values()].sort((x,y)=>y.length-x.length).every(g=>win(g,depth-1))){memo.set(key,true);return true;}
   }
   memo.set(key,false);return false;
 }
 const v=win(state,3);return {witnesses:W.length,v,memo:memo.size};
}
const small=finite(1);
if(small.v||small.witnesses!==236||small.memo!==155)throw Error("three-read lower bound");
console.log({upper:stats, lower:small});
```

The clean result and the erasure convention concern the local named tree, not global gluing or recovery of the rational coordinates.
