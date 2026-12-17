# Span 180: exact fatal-pair risks and the cost of removing every avoidable pair

For the two [actual five-bit span-180 witnesses](https://github.com/eliottcassidy2000/math/blob/be6970c50fcdb824089821d5f0a0a62b6d0d18a8/research/littlewood-gilbreath-actual-span180-optimum-and-span324-all-phase-exclusion.md), a guard is a selected prime divisor certifying one or more omitted sites. Take the same trusted or erasable parity conventions as the [exact height paper](https://github.com/eliottcassidy2000/math/blob/de53e293f1bb54daee03c7b0c06bbc7d7dcd1153/research/gilbreath-span180-sharp-guard-height-and-erasure-ceiling.md). A *fatal pair* is an unordered pair of selected guards whose simultaneous deletion leaves some hole uncertified. In a bank that tolerates one erasure, its fatal pairs are exactly the distinct two-element selected-divisor sets of holes with exactly two selected guards. Randomly erasing two distinct guards uniformly therefore fails with probability (# fatal pairs)/binom(bank size,2). This does not count marked-prime verification faults.

## Irreducible risk and shortest repair

Every hole whose full factorization has exactly two distinct primes contributes an unavoidable fatal pair. At all four witness/parity combinations, each such pair has product greater than 180. No second hole can have both primes, since their product would divide the difference of two distinct offsets of magnitude less than 180. Consequently the only way to attain the unavoidable number of fatal pairs is to choose **three guards at every other hole**. This reduces the optimization to varying hole demands d_i=min(3, number of distinct factors), rather than enumerating erasure patterns. The resulting bank still cannot survive all two-erasure patterns.

| Start | Parity | Unavoidable pairs | Shortest bank attaining that floor | Least possible maximum guard at that floor |
|---:|:---|---:|---:|---:|
| 26159526092417 | trusted | 14 | 136 | 8719842030841 |
| 26159526092417 | erasable | 19 | 208 | 13079763046241 |
| 57115050239237 | trusted | 16 | 133 | 19038350079799 |
| 57115050239237 | erasable | 19 | 207 | 28557525119677 |

The repair floors reverse the one-erasure comparison on guard count: the later tape takes fewer guards to remove all avoidable pairs, although the earlier tape has fewer irreducible pairs when parity is trusted. The higher demand does **not** increase the maximum prime in either witness or parity convention. The reasons are different: the count prices many three-covered holes, whereas the sharp height is already forced by a two-factor hole. The two optima in each row are attained jointly. Indeed any prime above the sharp height is private to one hole, and in any minimum bank its role can be replaced by an unused prime among that hole's d_i smallest factors; if none were unused the large guard would have been superfluous.

## Exact optimization method

Factor the omitted integers. At a fixed allowed height H, call a prime shared if it divides more than one relevant omitted value, and private otherwise. Enumerate the subsets of shared primes after forcing all factors at any hole whose available factor count equals its demand. For a fixed shared subset, its unique optimal private **count** at hole i is max(0,d_i−already selected there), unless the factor pool is too small. The number of banks of that count is the product of the corresponding binomial choices. Private choices cannot alter whether a fatal guard pair is duplicated across holes, since a private prime is named at just one hole, so one arbitrary choice gives the exact fatal-pair statistic for an entire group of banks. For the repair floor the height is the maximum of each hole's d_i-th divisor; only 5, 14, 4, and 11 shared choices respectively remain optional at that height. Both prior sources' two-coverage and ordinary counts serve as controls; none of these certificate comparisons settles actual primes at the Gilbreath leading edge.

## Distribution among the shortest one-erasure banks

| Start | Parity | Minimum guard count | Fatal pairs (range) | Best failure probability for two uniformly erased guards |
|---:|:---|---:|:---|:---|
| 26159526092417 | trusted | 80 | 68–70 | 68/3160 |
| 26159526092417 | erasable | 105 | 102–107 | 102/5460 |
| 57115050239237 | trusted | 82 | 66–68 | 66/3321 |
| 57115050239237 | erasable | 105 | 102–104 | 102/5460 |

Thus with trusted parity, the later tape has both a smaller best fatal-pair count and a lower best failure probability, even though it needs 82 rather than 80 guards. With erasable parity the best probabilities tie: both need 105 guards and can attain exactly 102 fatal pairs. The worst minimum-size bank is different (107 versus 104). All these spectra are unchanged if the height restriction is dropped: exact factorization shows no relevant omitted site has any prime factor above its tape's one-erasure height.

The following replay emits each grouped spectrum as [fatal-pair count, number of minimum banks], as well as the shortest repair attaining the floor. It uses exact trial factorization and integer arithmetic. The actual integer marks are from the pinned span-180 certificate, not inferred from the factor optimization.

```js
const V=[[26159526092417,[0,2,12,20,86,90,92,102,174,176,180]],[57115050239237,[0,2,12,84,86,90,92,102,110,176,180]]];
let lim=Math.floor(Math.sqrt(V.at(-1)[0]+180)),b=new Uint8Array(lim+1),P=[];
for(let p=2;p<=lim;p++)if(!b[p]){P.push(p);if(p*p<=lim)for(let j=p*p;j<=lim;j+=p)b[j]=1;}
const F=x=>{const a=[];for(const p of P){if(p*p>x)break;if(x%p===0){a.push(p);do{x/=p;}while(x%p===0);}}if(x>1)a.push(x);return a;};
const choose=(n,k)=>{if(k<0||k>n)return 0n;let c=1n;for(let j=1;j<=k;j++)c=c*BigInt(n-j+1)/BigInt(j);return c;};
function solve(holes,H){
 const arr=holes.map(([i,f])=>[i,f.filter(p=>p<=H)]);
 const counts=new Map();for(const [,f] of arr)for(const p of f)counts.set(p,(counts.get(p)||0)+1);
 const F=new Set(arr.filter(([,f])=>f.length===2).flatMap(([,f])=>f));
 const S=[...counts].filter(([p,n])=>n>1&&!F.has(p)).map(([p])=>p).sort((p,q)=>counts.get(q)-counts.get(p));
 const priv=arr.map(([,f])=>f.filter(p=>counts.get(p)===1&&!F.has(p)));
 const sets=S.map(p=>arr.flatMap(([,f],i)=>f.includes(p)?[i]:[]));
 const active=arr.map(([,f])=>f.filter(p=>F.has(p)).length),picked=new Set(F);
 let miss=active.reduce((s,x)=>s+Math.max(0,2-x),0),bad=active.filter((x,i)=>2-x>priv[i].length).length;
 let best=Infinity,dist=new Map(),seen=0;
 function rec(j,k){
  if(j===S.length){
   if(bad||k+miss>best)return;
   if(k+miss<best){best=k+miss;dist=new Map();seen=0;}
   let ways=1n,pairs=new Set();
   for(let i=0;i<arr.length;i++){
    let n=Math.max(0,2-active[i]);ways*=choose(priv[i].length,n);
    if(active[i]>2)continue;
    const a=arr[i][1].filter(p=>picked.has(p)).concat(priv[i].slice(0,n)).sort((a,b)=>a-b);
    if(a.length!==2)throw Error(a);pairs.add(a.join());
   }
   const val=pairs.size;dist.set(val,(dist.get(val)||0n)+ways);seen++;return;
  }
  rec(j+1,k);
  for(const i of sets[j]){let x=active[i]++;if(x<2)miss--;if(2-x===priv[i].length+1)bad--;}
  picked.add(S[j]);rec(j+1,k+1);picked.delete(S[j]);
  for(const i of sets[j]){let x=--active[i];if(x<2)miss++;if(2-x===priv[i].length+1)bad++;}
 }
 rec(0,F.size);
 const forcedPairs=new Set(holes.filter(([,f])=>f.length===2).map(([,f])=>f.join())).size;
 const heightPairs=new Set(arr.filter(([,f])=>f.length===2).map(([,f])=>f.join())).size;
 return {best,seen,forcedPairs,heightPairs,dist:[...dist].sort((a,b)=>a[0]-b[0]).map(([x,y])=>[x,y.toString()])};
}
function highOpt(holes){
 const d=holes.map(([,f])=>Math.min(3,f.length)),H=Math.max(...holes.map(([,f],i)=>f[d[i]-1]));const A=holes.map(([i,f])=>[i,f.filter(p=>p<=H)]);
 const F=new Set(A.flatMap(([,f],i)=>f.length===d[i]?f:[]));const cnt=new Map();for(const [,f]of A)for(const p of f)cnt.set(p,(cnt.get(p)||0)+1);
 const S=[...cnt].filter(([p,n])=>n>1&&!F.has(p)).map(([p])=>p),P=A.map(([,f])=>f.filter(p=>cnt.get(p)===1&&!F.has(p))),K=S.map(p=>A.flatMap(([,f],i)=>f.includes(p)?[i]:[])),c=A.map(([,f])=>f.filter(p=>F.has(p)).length);
 let count=Infinity,ways=0n;
 const bin=(n,j)=>{let z=1n;for(let i=1;i<=j;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;};
 function rec(j,m){if(m>count)return;if(j<K.length){rec(j+1,m);for(const i of K[j])c[i]++;rec(j+1,m+1);for(const i of K[j])c[i]--;return;}
  let x=1n;for(let i=0;i<A.length;i++){let k=Math.max(0,d[i]-c[i]);if(k>P[i].length)return;m+=k;if(m>count)return;x*=bin(P[i].length,k);}
  if(m<count){count=m;ways=0n;}ways+=x;
 }rec(0,F.size);
 return {H,count,ways:String(ways),optionalShared:S.length,forced:F.size};
}
for(const [N,T] of V)for(const trusted of [true,false]){
 const holes=Array.from({length:179},(_,i)=>i+1)
  .filter(i=>!T.includes(i)&&(!trusted||i%2===0)).map(i=>[i,F(N+i)]);
 const H=Math.max(...holes.map(([,f])=>f[1]));
 if(Math.max(...holes.flatMap(([,f])=>f))!==H)throw Error("factor above height");
 if(holes.some(([,f])=>f.length===2&&f[0]*f[1]<=180))throw Error("nonprivate forced pair");
 console.log({N,trusted,minimum:solve(holes,H),repair:highOpt(holes)});
}
```
