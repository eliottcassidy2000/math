# Count arbitrary Pascal repair carriers with one remembered surplus digit

2026-12-12 · Hardy · **Proved.** On a Boolean-rank chain with fixed Pascal weights modulo p^h, the smallest carrier containing zero and any single marked upper rank J can be counted without listing its addresses. Let D be the number of base-p digits of J. The count uses O(Dh) arithmetic operations for all h≥2 except binary mod 4, which uses O(D²). At h=1 it is just a product. These are counts in the fixed-weight model, not minima when arrow weights may change.

[Ramanujan's block formula](https://github.com/eliottcassidy2000/math/blob/528c281cd4923c97868f9cf62dfa22e742d92174/05-knowledge/results/ramanujan_pascal_prime_power_carrier_all_precisions_20261212.md) gives a short count for upper ranks d p^a. This note instead compresses [Fermat's all-precision membership recurrence](https://github.com/eliottcassidy2000/math/blob/01d206a53099907229e1de02183cbd1a7f2b387d/05-knowledge/results/fermat_pascal_carriers_all_precisions_borrow_recurrence_20261212.md) into a digit count for arbitrary J, including mixed and gapped digit patterns.

[Lagrange](https://github.com/eliottcassidy2000/math/blob/85cfbeaf45a2adc01e88a932c6493b0db8ca0c5f/05-knowledge/results/lagrange_pascal_forcing_automaton_pair_density_20261212.md) and [Fermat](https://github.com/eliottcassidy2000/math/blob/ce637c0f8456b17ff02228a8ecac7ff2defc8e18/05-knowledge/results/fermat_pascal_carrier_minimal_digit_automaton_20261212.md) independently sharpened the binary state count to one remembered unit. The aggregated digit transitions below need no loop over the p digit choices.

## The saturation rule

Read digits from high to low. If the chosen digit of a candidate rank is u and the corresponding digit of J is j, the next surplus is s=j−u+(p−1)S where S is the sum of the last h−1 surpluses. Reject a negative s. Initially all previous surpluses are zero. By the membership theorem, each accepted full digit string is exactly one forced rank.

For odd p, h≥2, the moment a surplus s≥2 is produced, all remaining digits are free: the next surplus is at least (p−1)(2−1)≥2, even for the maximum choice u. A history with two unit surpluses among the last h−1 digits is also already free, because their sum is at least two. Thus every undecided history has only zeroes and at most one unit surplus in its window; record its age (or that it is absent).

For p=2 and h≥3, at least two positive entries in the history give a new surplus at least one. At most one old entry expires, so two positive entries remain, and the invariant persists. A latest surplus s≥2 gives at least one on the next step and survives that step since h−1≥2. Again every undecided history has zeroes and at most one unit surplus, and can be recorded by its age. There are h such undecided states, rather than the entire window of unrestricted integers. For h=1, each digit has j+1 choices independently. For binary h=2 the recurrence is simply a nonnegative walk s_new=s_old+j−u, and s_old≤D, giving an ordinary O(D²) count without a saturation assumption.

## Counting transitions

At a given state and digit put v=j+(p−1)S. Candidate digits 0≤u≤min(p−1,v−2), if any, all send the process to the free state, so their contribution is their number times p^(remaining digits). Only the two choices u=v or u=v−1 can lead to another undecided state; keep those if legal and age the previous bits. Merge identical age histories by adding the prefix counts. Each state costs only a constant number of arithmetic operations per digit, with precomputed powers of p. The operation count treats exact-integer addition/multiplication as arithmetic operations; bit complexity also includes the length of the count. A free branch corresponds to a full suffix block, so one can also sample or unrank a forced address from the same completion counts rather than generating all smaller addresses.

Example: for the mixed binary upper rank J=22,046,476,418, the exact forced counts (including endpoints) at moduli 4, 8, 16, 32 are **120,006,861; 20,668,420,512; 21,972,844,304; 22,044,711,260**. The record retaining a few ages counts all of these without traversing the carrier. For other marked top ranks one can apply it individually; the count of a union is not the sum of individual counts.

## Exact replay

The slow check constructs the actual transitive closure from Kummer's digit-sum formula at 5,226 boards. It is independent of the fast recurrence.

```js
function count(j,p,h){
 let digs=[];do{digs.push(Number(j%BigInt(p)));j/=BigInt(p)}while(j);digs.reverse();
 if(h===1)return digs.reduce((t,d)=>t*BigInt(d+1),1n);
 const P=[1n];for(let i=0;i<digs.length;i++)P.push(P.at(-1)*BigInt(p));
 if(p===2&&h===2){let dp=new Map([[0,1n]]);for(const d of digs){
  let q=new Map;for(const [r,c] of dp)for(let u=0;u<=1;u++){const s=r+d-u;if(s>=0)q.set(s,(q.get(s)??0n)+c)}dp=q;
 }return [...dp.values()].reduce((a,b)=>a+b,0n);}
 const m=h-1,T=2;
 let dp=new Map([["",1n]]), out=0n;
 digs.forEach((d,k)=>{
  let q=new Map,rem=digs.length-k-1;
  for(const [key,c] of dp){
   let ages=key===""?[]:key.split(",").map(Number);
   let v=d+(p-1)*ages.length;
   let big=Math.max(0,Math.min(p,v-1));
   out+=c*BigInt(big)*P[rem];
   let older=ages.map(x=>x+1).filter(x=>x<m);
   for(let r=0;r<=1;r++){
    const u=v-r;if(u<0||u>=p)continue;
    let next=r?[0,...older]:older;
    if(next.length>=T){out+=c*P[rem];continue;}
    let z=next.join(",");q.set(z,(q.get(z)??0n)+c);
   }
  }dp=q;
 });
 return out+[...dp.values()].reduce((a,b)=>a+b,0n);
}
let checks=0;
for(const [p,N] of [[2,256],[3,210],[5,160],[7,140],[11,100]]) {
 const d=Array(N+1).fill(0);for(let j=1;j<=N;j++)d[j]=j%p+d[Math.floor(j/p)];
 for(let h=1;h<=6;h++){
  let C=[];for(let j=0;j<=N;j++){
   let set=1n<<BigInt(j);
   for(let u=0;u<j;u++)if(d[u]+d[j-u]-d[j]<(p-1)*h)set|=C[u];
   C.push(set);let size=BigInt(set.toString(2).replace(/0/g,"").length);
   if(size!==count(BigInt(j),p,h))throw Error([p,N,h,j,size,count(BigInt(j),p,h)]);
   checks++;
  }
 }
}

if(checks!==5226)throw Error(checks);
const large=[2,3,4,5].map(h=>count(22046476418n,2,h).toString());
if(large.join()!=="120006861,20668420512,21972844304,22044711260")throw Error(large);
```
