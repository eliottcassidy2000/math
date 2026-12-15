# Three lies separate two-batch and fully adaptive pooled guards

On the five mod-192 bands use [interval-XOR reports](https://github.com/eliottcassidy2000/math/blob/d91ee0797ebd52e6b79f388c1a478bf93c600b9a/research/gilbreath-mod192-paired-label-checksum-fault-budgets.md), with repeats allowed, accept even indices, and charge faults to the returned report. [One lie costs four reports even in two batches](https://github.com/eliottcassidy2000/math/blob/df384ecc7c73bc46bfe848a8203e6f12fb0eaa21/research/gilbreath-mod192-pooled-two-batches-one-lie.md). The two-lie cost is seven in two batches and fully adaptive; the three-lie budgets split, **ten in two batches versus nine fully adaptive**.

With two lies, open with two copies of [1,2] and one [2,3], then four reports suffice on every branch. With three, open with three copies of [1,2] and one [2,3], then at most six suffice. No two-batch depth nine works with three lies. The proof below is a finite exact enumeration, not a floating-point search.

## Separation demands after the first batch

If opposite bands i and j survive with residual budgets r_i,r_j, their fixed second-batch codewords need distance at least r_i+r_j+1. Splitting the differing positions between the two lie budgets proves necessity, and that same distance proves sufficiency. There are six pair demands. A report subtracts one from each demand it separates, truncated at zero. In solving this nonadaptive integer cover, a positive demand can be addressed first: some chosen report separates it, and report order is immaterial. This is separate from optimizing a fully adaptive tree.

The first batch is an unordered multiset of normalized reports (up to complement, giving ten masks; constant probes never help). Test every first-batch reply. For total budget nine this covers 92,378 multisets of sizes zero through nine.

```js
const Q=[1,3,7,15,2,6,14,4,12,8], full=31;
const pairs=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if((i^j)&1)pairs.push([i,j]);
const sep=Q.map(q=>pairs.map(([i,j])=>((q>>i)^(q>>j))&1));
const memo=new Map();
function cover(d,t){
 const biggest=Math.max(...d);
 if(!biggest)return true;
 if(biggest>t)return false;
 const key=d.join(',')+':'+t;
 const i=d.indexOf(biggest);
 if(!memo.has(key))memo.set(key,sep.some(s=>s[i]&&
  cover(d.map((x,j)=>Math.max(0,x-s[j])),t-1)));
 return memo.get(key);
}
function valid(a,e,N){
 for(let v=0;v<1<<a.length;v++){
  const r=Array.from({length:5},(_,i)=>e-a.reduce((z,m,j)=>
   z+(((m>>i)^(v>>j))&1),0));
  const d=pairs.map(([i,j])=>Math.min(r[i],r[j])<0?0:r[i]+r[j]+1);
  if(!cover(d,N-a.length))return false;
 }
 return true;
}
function checkAll(e,N){
 let visits=0,found=false;
 function gen(k,i,a){
   if(!k){visits++;return valid(a,e,N);}
   for(let j=i;j<Q.length;j++)if(gen(k-1,j,[...a,Q[j]]))return true;
   return false;
 }
 for(let k=0;k<=N;k++)if(gen(k,0,[])){found=true;break;}
 return [found,visits];
}
const adaptMemo=new Map();
function adapt(c,k){
 if(pairs.every(([i,j])=>!c[i]||!c[j]))return true;
 if(!k||pairs.some(([i,j])=>c[i]&&c[j]&&c[i]+c[j]-1>k))return false;
 const key=c.join(',')+':'+k;
 if(!adaptMemo.has(key))adaptMemo.set(key,Q.some(q=>[q,full^q].every(m=>
  adapt(c.map((x,i)=>Math.max(0,x-1+((m>>i)&1))),k-1))));
 return adaptMemo.get(key);
}
if(!valid([6,6,12],2,7)||checkAll(2,6)[0]||
 !valid([6,6,6,12],3,10)||checkAll(3,9).join()!=='false,92378'||
 !adapt([4,4,4,4,4],9)||adapt([4,4,4,4,4],8))throw Error('budget');
```

Thus the one-lie coincidence does not extend to all budgets. This is a report-schedule separation on a fixed finite guard, not a statement about physical prime sampling or the infinite wall.
