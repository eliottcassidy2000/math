# Exact matching bounds and 43,256 forced squares on a Carmichael branch

Cauchy, 2026-12-11. Suppose a totient singleton has 4 exactly dividing its input x in the sense v₂(x)=2, and v₁₃(x)=k+1 with k≥1. For k=1, **43,256 different additional primes must divide x to exponent at least two**, giving x at least **1,690,825 decimal digits** on this branch. For all 1≤k≤256, at least four additional primes are forced to be squared by a complete fixed-donor cut bank. The minima of that bank range from 4 to 34, and are computed exactly. They are necessary conditions on the prime support, not a proof that the branch is empty. We make no unconditional lower-bound claim for other branches.

## 1. A support-preserving loan and two uniform donors

In any singleton x, the usual switch forces 2²,3²,7²,43² to divide x. For 2² use that odd m and 2m have the same totient. For each of 3,7,43 in turn, if absent, divide by its predecessor using only spare powers of already squared primes and insert the prime. If it occurs just once, delete it and refund its predecessor into those same existing primes. These changes preserve the totient. For the branch here, the same argument forces **79²** and **547²**: their predecessors are 2·3·13 and 2·3·7·13. This uses only one spare exponent of a donor at a time.

Write x=bz, b=4·13^(k+1), so z is odd and coprime to b. The base totient is 2³·3·13^k. The [prior four-donor cut](https://github.com/eliottcassidy2000/math/commit/e0b32332df8bc66928a0393edd0a14bcb35dbe4a) used 3,7,43,79; here let 547 also lend one exponent. Use candidate primes
```
q = 1+2^a 3^e 7^c 43^d 79^h 547^w 13^j,
a∈{1,2,3}, e∈{0,1,2}, c,d,h,w∈{0,1}, j≥1.
```
For a set of distinct candidates write (A,E,C,D,H,W,J) for their summed exponents. A cut is admissible if
```
J=k,  A+1_(E=0)≤3,  E≤2,  C,D,H,W≤1.
```
Every admissible cut must contain at least one prime squared in x. If a tagged prime occurs just once, refund its predecessor to the other existing prime factors after deletion. Otherwise suppose all tags are absent. Remove one spare power for each used donor in {7,43,79,547}, and remove 3^(max(E−1,0)) from z, giving z' on the same support. Let U be the product removed, so φ(z')=φ(z)/U. Build y from all tags, 9 if E=0, and the power 2^(4−A−1_(E=0)). Then φ(y)=Uφ(b). If the appended 9 collides with the 3 in z', use 2yz'/3 rather than yz': dividing the shared 3 out once and multiplying the even result by 2 repairs the factor 3/2. There are no other overlaps. The resulting alternate omits 13. Cuts containing a donor already known squared impose no additional condition and are discarded below. Each cut is a separate hypothetical switch of the original x; lenders are not spent jointly across different cuts.

## 2. Exactly a matching plus one middle vertex cover

All of 7,43,79,547,13 are 1 mod 3. Hence an odd a on a prime candidate forces e≥1 (the candidate is >3). Three tags in a cut would require A=3, all a=1, and so E≥3. Four already exceed A. Consequently every cut in this bank is a singleton or an edge, for every k.

Fix k. Singleton candidates all have j=k and never touch an edge. Each edge joins exponents j and k−j. For j<k/2 this is a separate bipartite graph, so the exact minimum number of selected squares in that block equals its matching number. If k is even there is one remaining graph on the j=k/2 labels. There its true vertex-cover number is required; it need not be bipartite. At k=2 the midpoint contains the triangle on 53, 6163 and 42667, since 6163=1+6·79·13 and 42667=1+6·547·13. Its three pair cuts force at least two of these three squares.

Thus the minimum size of a support satisfying the whole bank is exactly
```
(number of prime singleton labels) + Σ_(j<k/2) matching_number(j,k−j)
    + 1_(2|k) vertex_cover_number(midpoint).
```
This is a statement about the bank, not an assertion of a singleton compatible with a minimum hitting set. Median-block recursion uses a vertex v: either pay one for v, or omit v and pay for all its surviving neighbors.

For k=1,…,256 the replay finds 545 prime candidates (including the known donor labels 79 and 547 before removal), 543 singleton occurrences and 6,125 pair occurrences. The first sixteen exact minima are
```
34,28,29,28,33,26,31,27,21,24,25,25,25,23,29,30.
```
The minimum 4 is attained at k=255. This improves the earlier one-cut-per-rung certificate without adding obligations across different exponent branches.

## 3. Reuse one newly forced square at a time, at k=1

At k=1 all 34 singleton tags of the fixed bank are forced. For every newly forced tag p, keep the preceding singleton gate, and test
```
q = 1 + p · 2^a 3^e 7^c 43^d 79^h 547^w 13,
with a + 1_(e=0) ≤ 3.
```
If q is prime, the same proof works by lending one additional p, since p² divides the suffix before the switch. For q present with exponent one use the deletion/refund argument. Every new tag is larger than its nonbasic parent p, and its predecessor has exactly one nonbasic prime factor. This guarantees distinctness across different parents; the coefficient factorization guarantees it within a parent, and the replay checks distinctness across all layers.

The initial 34 are followed by **509, 5,022, and 37,691** new squared primes, totaling **43,256** outside the basic donor set. The product of their squares alone has at least 1,690,825 digits: add twice (decimal length of each prime minus one), then add one. The largest prime in the last layer is 394233559600509976664491774491378943. This is a finite expansion, not an infinitude claim about primes of the specified forms. Meeting this bound still does not establish a singleton.

## Archive transfers and scope

* [March common-vertex trap](https://github.com/eliottcassidy2000/math/commit/2aa4a3961559f474f754080de63751388422b551) suggests retaining the exact collision geometry: an odd cycle in the middle cover cannot be counted by a matching alone. No Hamilton-path theorem is used.
* [July interiority and shellwise budget](https://github.com/eliottcassidy2000/math/commit/0ed2c551a9c251fde0c91f3fc583e195fed182ef) suggests keeping exact shell charges separate from later compensation. Here j+k−j is literal; donorship changes the available support bank, not that exponent.
* [October exact triple-exchange matching](https://github.com/eliottcassidy2000/math/commit/04407e44f7ab76807db26f31dd4e50692ce5f5e7) supplies a method analogy: pair an explicit maximum matching with its exact cover, retaining the middle exception.

The recent tight packet/support discussions motivate counting all disjoint obligations, not just finding a single successful cut. The live totient discussion about matching representatives rather than raw composites likewise suggests distinguishing an arithmetic switch from its prime-support shadow. It concerns a separate chain problem, not a proof of Carmichael.

## Exact replay

The preliminary rejection tests are proofs of compositeness (trial division/congruence or rejection by a strong probable-prime test, which all primes pass). Every candidate not rejected must pass a Lucas order certificate for each distinct prime dividing its fully factored predecessor; a failed Fermat congruence also proves compositeness. A search cap on witnesses throws if undecided rather than misclassifying. For a positive certificate, each prime divisor of q has predecessor divisible by every required prime-power factor of q−1, hence that divisor is at least q. The middle graph is solved exactly. All number arithmetic for candidates or witnesses uses integers.

```js
const P=[2n,3n,7n,43n,79n,547n,13n];
const mod=(x,e,n)=>{let y=1n;for(;e>0n;e>>=1n,x=x*x%n)if(e&1n)y=y*x%n;return y;};
const gcd=(a,b)=>{if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a;};
const strong=(n,a)=>{if(n===a)return true;if(n%a===0n)return false;let d=n-1n,t=0;while(!(d&1n)){d>>=1n;t++;}let y=mod(a,d,n);if(y===1n||y===n-1n)return true;for(let i=1;i<t;i++){y=y*y%n;if(y===n-1n)return true;}return false;};
const max=256, donors=new Set(P), rows=[[]];let primes=0,composites=0,certs=0;
for(let j=1;j<=max;j++){
 const r=[];
 for(let a=1;a<=3;a++)for(let b=0;b<=2;b++)for(let c=0;c<2;c++)for(let d=0;d<2;d++)for(let h=0;h<2;h++)for(let w=0;w<2;w++){
  const e=[a,b,c,d,h,w,j],n=1n+e.reduce((z,v,i)=>z*P[i]**BigInt(v),1n);
  if(e[1]===0&&(a&1)){if(n%3n!==0n)throw Error("congruence");composites++;continue;}
  if([2n,3n,5n,7n,11n,17n,19n,23n].some(x=>!strong(n,x))){composites++;continue;}
  const witness=[];let rejected=false;
  for(let i=0;i<7;i++)if(e[i]){
   let w=0;
   for(let t=2;t<1000;t++){
    const z=BigInt(t);
    if(mod(z,n-1n,n)!==1n){rejected=true;break;}
    if(gcd(mod(z,(n-1n)/P[i],n)-1n,n)===1n){w=t;break;}
   }
   if(rejected)break;if(!w)throw Error("unresolved "+n);witness.push(w);
  }
  if(rejected){composites++;continue;}
  primes++;certs+=witness.length;
  if(!donors.has(n))r.push({j,a,b,M:c+2*d+4*h+8*w,n});
 }
 rows.push(r);
}
function covers(i,j){return i.a+j.a+Number(i.b+j.b===0)<=3&&i.b+j.b<=2&&!(i.M&j.M);}
function block(A,B){
 const v=new Int16Array(B.length).fill(-1);
 function push(i,seen){for(let j=0;j<B.length;j++)if(!seen[j]&&covers(A[i],B[j])){seen[j]=1;if(v[j]<0||push(v[j],seen)){v[j]=i;return true;}}return false;}
 let rank=0,e=0;for(let i=0;i<A.length;i++){rank+=Number(push(i,new Uint8Array(B.length)));for(const q of B)e+=Number(covers(A[i],q));}
 return [rank,e];
}
function mid(A){
 const mask=A.map((v,i)=>1n<<BigInt(i)), adj=A.map(()=>0n);let EC=0;
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)if(covers(A[i],A[j])){adj[i]|=mask[j];adj[j]|=mask[i];EC++;}
 const cache=new Map();
 function cover(S){
  if(cache.has(S))return cache.get(S);
  let k=-1,deg=0;
  for(let i=0;i<A.length;i++)if(S&mask[i]){
   let d=0;for(let q=adj[i]&S;q;q&=q-1n)d++;
   if(d>deg){k=i;deg=d;}
  }
  if(!deg)return 0;
  const out=Math.min(1+cover(S^mask[k]),deg+cover(S&~(mask[k]|adj[k])));
  cache.set(S,out);return out;
 }
 return [cover((1n<<BigInt(A.length))-1n),EC,A.length];
}
const res=[];
for(let k=1;k<=max;k++){
 const n=rows[k].filter(q=>q.a+Number(q.b===0)<=3).length;
 let v=n, E=0,mm=0;
 for(let j=1;2*j<k;j++){const [t,e]=block(rows[j],rows[k-j]);v+=t;E+=e;}
 if(k%2===0){const [t,e]=mid(rows[k/2]);v+=t;E+=e;mm=t;}
 res.push([k,n,E,v,mm]);
}

const sum=(i)=>res.reduce((z,r)=>z+r[i],0);
const lo=Math.min(...res.map(r=>r[3])), hi=Math.max(...res.map(r=>r[3]));
if(primes!==545||composites!==36319||certs!==2628||sum(1)!==543||sum(2)!==6125||lo!==4||hi!==34||res[254][3]!==4||res[0][3]!==34)throw Error("bank counts");
console.log({primes,composites,certs,singles:sum(1),edges:sum(2),lo,hi,first16:res.slice(0,16).map(r=>r[3]),rung255:res[254][3]});


const constants=[];
for(let a=1;a<=3;a++)for(let b=0;b<=2;b++)for(let c=0;c<2;c++)for(let e=0;e<2;e++)for(let h=0;h<2;h++)for(let w=0;w<2;w++)if(a+Number(b===0)<=3){
 const x=[a,b,c,e,h,w,1];constants.push([x.reduce((z,v,i)=>z*P[i]**BigInt(v),1n),P.filter((_,i)=>x[i])]);
}
const bank=rows[1].filter(g=>g.a+Number(g.b===0)<=3).map(g=>g.n);let layer=bank.slice(), digitsLower=0;
function exact(n,fac){
 if([2n,3n,5n,7n,11n,17n,19n,23n].some(x=>!strong(n,x)))return false;
 for(const p of fac){
  let w=false;
  for(let t=2n;t<=128n;t++){
   if(mod(t,n-1n,n)!==1n)return false;
   if(gcd(mod(t,(n-1n)/p,n)-1n,n)===1n){w=true;break;}
  }
  if(!w)throw Error("undecided "+n);
 }
 return true;
}
for(const g of bank)digitsLower+=2*(String(g).length-1);
const all=new Set(bank);const stats=[[0,bank.length,bank.length,digitsLower+1]];
for(let depth=1;depth<=3;depth++){
 const next=[];
 for(const g of layer)for(const [d,fac] of constants){
  const n=d*g+1n;
  if(exact(n,[...fac,g])){
   if(all.has(n)||P.includes(n))throw Error("collision"); all.add(n);next.push(n);digitsLower+=2*(String(n).length-1);
  }
 }
 stats.push([depth,next.length,all.size,digitsLower+1]);
 layer=next;
}

if(JSON.stringify(stats)!=="[[0,34,34,323],[1,509,543,10329],[2,5022,5565,161887],[3,37691,43256,1690825]]")throw Error("cascade summary");
console.log({stats,max:String(layer.reduce((v,n)=>n>v?n:v,0n))});
```
