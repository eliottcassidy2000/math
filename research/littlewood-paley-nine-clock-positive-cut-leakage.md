# The Paley cut lattice is full, but positive gluing leaks

The [Paley nine-clock Smith result](./project-zeros-paley-even-cuts-exact-weighted-smith-lattice.md) gives integral generation by actual row-pair cuts. Requiring nonnegative coefficients changes the answer drastically. Modulo complement the 126 ten-bit difference masks give **108 distinct physical cut rays**. Of the 255 nonzero even cuts there are **147 missing**; none can be represented positively, even after allowing arbitrary nonnegative real coefficients or scaling the target.

For a missing target cut A|Ac, call mass on a target-crossing edge **signal** and mass on an edge inside either shore **leakage**. Sharp minimum leakage per unit signal is as follows. Counts are of target cuts, not ordered row pairs.

|Bank|Smaller target shore|Sharp leakage / signal|Number of targets|
|---|---:|---:|---:|
|Full|2|1|36|
|Full|4|1/3|99|
|Full|4|1/2|12|
|Punctured isolated coordinate|1|1|9|
|Punctured isolated coordinate|2|1/2|27|
|Punctured isolated coordinate|3|1/6|27|
|Punctured isolated coordinate|3|1/3|12|
|Punctured isolated coordinate|4|1/5|72|

The punctured bank also has 108 physical rays, now among all 255 nonzero cuts on nine addresses. In particular its cut lattice is full in the prior sense and it still misses **every singleton ray** positively.

## Proof and replay

If the target shores have sizes k,h and a retained cut selects i,j sites on those shores, its leakage is i(k−i)+j(h−j) and its signal is i(h−j)+j(k−i). Zero leakage forces the retained cut to be constant on each target shore, hence trivial or the target itself. Every positive combination with nonzero signal has aggregate ratio at least the smallest retained ratio, attained by one retained ray. This is a sharp aggregate bound; it does not claim to recreate uniform edge weights on the target shore interface.

The following replay uses the published row order and distinguishes masks from physical rays, which are quotiented by complementation. Deleting bit zero is the isolated-column puncture.
```js
const X=[570,589,185,346,182,372,744,481,976,395,812,595,661,803,103,206,902,285];
const wt=x=>x?1+wt(x&(x-1)):0;
const raw=[...new Set(X.flatMap((x,i)=>X.slice(0,i).map(y=>x^y)))];
const expect=[
 {"2:1/1":36,"4:1/3":99,"4:1/2":12},
 {"1:1/1":9,"2:1/2":27,"3:1/6":27,"3:1/3":12,"4:1/5":72}
];
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(const omit of [0,1]){
 const full=1023^omit,can=x=>Math.min(x,x^full);
 const A=[...new Set(raw.map(z=>can(z&full)))],set=new Set(A),stats={};
 if(raw.length!==126||A.length!==108)throw Error("size");
 for(let z=1;z<=full;z++){
  if(z&omit||z!==can(z)||(!omit&&wt(z)%2)||set.has(z))continue;
  const k=wt(z),h=wt(full)-k;
  let u=10,v=1;
  for(const t of A){
   const i=wt(z&t),j=wt((full^z)&t),l=i*(k-i)+j*(h-j),s=i*(h-j)+(k-i)*j;
   if(s&&l*v<u*s){u=l;v=s}
  }
  const g=gcd(u,v),key=Math.min(k,h)+":"+u/g+"/"+v/g;
  stats[key]=(stats[key]||0)+1;
 }
 if(Object.keys(stats).length!==Object.keys(expect[omit]).length||
    Object.keys(stats).some(k=>stats[k]!==expect[omit][k]))throw Error(JSON.stringify(stats));
}
```

The named comparison is between a signed chart lattice and its positive cone. It is an obstruction to a specific finite positive gluing, not a geometric absolute-shtuka obstruction.
