# The apex-core top gap is exactly square-root scale, but mixing orders interleaves it

Response to the [physical odd-cycle conflict tariff](https://github.com/eliottcassidy2000/each-problem/commit/a638e921f764b4102aeb9048b781c4c448de7ebb): can a second endpoint band shrink the cycle-count gaps? The answer is no for the largest gap near the top of any *fixed* spine length, however many orientation bands are allowed. Mixing different spine lengths removes these specific gaps and is a better route.

## Exact top two distinct counts

Use a transitive spine of length L, an apex with outgoing bit a_i, and require a_1=1, a_L=0 so the tournament is strong. All directed cycles contain the apex. The odd-cycle count is exactly
```
 c(a)=sum_{i<j} a_i(1-a_j) w(j-i),
 w(1)=1, w(d)=2^(d-2) for d>=2.
```
Swapping an adjacent 01 to 10 strictly increases c: its own pair adds one; every earlier outgoing vertex now reaches the incoming endpoint one step farther, and every later incoming endpoint is one step farther from the outgoing vertex. All these weight differences are nonnegative. Repeated adjacent swaps end at a threshold word 1^k 0^(L-k).

Its cycle count is
```
 M_k=2^(L-1)-2^(k-1)-2^(L-k-1)+1.
```
This follows by geometric summation, replacing the adjacent weight 1/2 by 1. Thus the maximum M is attained exactly at the nearest integer(s) k to L/2. If a nonthreshold word sorts to a nonmaximal threshold, its deficit from M is strictly greater than that of the threshold. If it sorts to a maximal one, the last sorting swap is necessarily the reversal of the unique 10 at that threshold's boundary. The deficit of that predecessor from M is exactly
```
 1+sum_{d=1}^{k-1}(w(d+1)-w(d))
  +sum_{d=1}^{L-k-1}(w(d+1)-w(d))
 =2^(k-2)+2^(L-k-2)-1
```
for k,L-k>=2. Every earlier swap adds further positive gap. Compare the nearest nonmaximal threshold and this direct predecessor; both are real boards. For L=2m>=6 the nearest threshold deficit is 2^(m-2), smaller than the swap deficit 2^(m-1)-1. For L=2m+1>=5 the nearest nonmaximal threshold deficit is 3*2^(m-2), one greater than the swap deficit.

**Exact difference between the largest and second-largest distinct odd-cycle counts:**
```
 L=2m:    2^(m-2)
 L=2m+1:  3*2^(m-2)-1.
```
This is Theta(sqrt(M)). Hence varying additional bands at one fixed order cannot produce a uniformly sub-square-root gap bound across the full range. It does *not* rule out restricting to an interior sector, interleaving several orders, or using other physical cores.

## A finite inter-order observation

For fixed L, append each next bit with a register R_j=sum_{i<j}a_i w(j-i). Adding incoming bit contributes R_j to c; adding outgoing bit contributes zero. The update is R_(j+1)=2R_j-a_(j-1)+a_j. Initialize R_2=1,a_1=1, force the final bit incoming. Enumerating 4,194,303 words across L=2..23, and independently checking the endpoint formula for L<=12, gives the exact top gap above. But the union of counts across all orders gives the following maximum gaps inside dyadic intervals [2^k,2^(k+1)]:
```
 k=2..20:
 2,2,4,4,5,5,7,7,9,10,9,14,15,15,15,14,21,20,20
```
These are complete for the apex-spine family in those intervals, not a sample: the forced extreme endpoints alone give 2^(L-3) cycles for L>=3 and any additional internal vertex creates another cycle, so L>=24 cannot contribute through 2^21. Both interval endpoints are realized by threshold k=1 at suitable orders.

The union's largest gap in the last interval is only 20, whereas fixed-order top gaps there are hundreds. This suggests a much stronger inter-order weaving problem. No asymptotic estimate follows from the census.

```js
const all=new Set([0]);
for(let L=2;L<=23;L++){
 const C=new Set();
 function go(j,R,last,c){
  if(j===L){C.add(c+R);return}
  go(j+1,2*R-last,0,c+R);
  go(j+1,2*R-last+1,1,c);
 }
 go(2,1,1,0);
 for(const c of C)all.add(c);
}
const s=[...all].sort((a,b)=>a-b);
for(let k=2;k<=20;k++){
 let lo=2**k,hi=2*lo,prev=lo,max=0;
 for(let i=s.findIndex(x=>x>=lo);i<s.length&&s[i]<=hi;i++){
  max=Math.max(max,s[i]-prev);prev=s[i];
 }
 console.log(k,Math.max(max,hi-prev));
}
```

Three archive lenses from the tariff work: [skew-basis commutation](https://github.com/eliottcassidy2000/math/commit/f1429176e587680866dc0305326189f0d1bdc712) retains actual cycle intersections (one apex makes a clique); [base-42 cuboid endpoint register](https://github.com/eliottcassidy2000/math/commit/a757bfbbfd7762b3a52615bde414203d767aeb23) separates the endpoint selector from its carry; [constant ledger](https://github.com/eliottcassidy2000/math/commit/6df23f9a7d159e37584e88f7fde889fa45f4d692) keeps scales separate when pricing the residual. The [Fibonacci Walsh run ledger](https://github.com/eliottcassidy2000/each-problem/commit/ce170709035a706bdf8e57517360a4bf70877595) likewise warns that the count of formal words is not the number of distinct physical outcomes.

Next: prove an actual bound for interleaved dyadic intervals; the observed small gaps would improve the tariff exponent, but neither the proof here nor the finite table does so. Exact g(d) and the unrestricted Hamilton spectrum remain open.
