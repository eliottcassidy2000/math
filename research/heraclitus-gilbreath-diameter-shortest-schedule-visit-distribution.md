# The full-buffer count on all eight diameter pairs

In the [17-slot reconstruction graph](https://github.com/eliottcassidy2000/math/blob/28fc8992af9fa0bed672f0371efb45f8924c453e/research/erdos-gilbreath-two-spare-reads-connect-optimal-banks.md) there are eight pairs of optimal banks at distance 18. For all eight, a shortest route visits size 17 at least **three** and at most **eight** times, and every count between those extremes occurs. The exact pooled distribution over one orientation per pair is
```
visits       3          4          5          6          7          8
routes       65280   863040   4702288   13305164   19817520   12770912
total        51524204
```
This is a count of distinct sequences of single-address adds and drops, not a count of intermediate banks, extra tapes, or available primes. The number of full-buffer visits need not be determined by the route length. The [hard distance-six bridge](https://github.com/eliottcassidy2000/math/blob/c8c4ae32586a4c16e9b75e3a6c8ebb78eef553ec/research/gilbreath-bridge-precedence-needs-no-early-return.md) has a fixed number of such visits; the diametral routes do not.

## Exact table

Banks are the usual zero-based bit masks. The six columns after the separator count visits 3 through 8, respectively.
```
4745021101580 5154271450250 : 8640 112464 605440 1698732 2517364 1617864
4745021101196 5154271450634 : 8832 115912 627112 1764088 2620256 1696384
4745020610060 5154271941770 : 8832 115512 622760 1743440 2568276 1636440
4745021101578 5154271450252 : 8640 112608 606136 1697848 2508804 1607964
4745020609676 5154271942154 : 8640 113104 611088 1716760 2542184 1632856
4745021101194 5154271450636 : 6528 90616 514912 1510828 2323300 1543008
4745020610058 5154271941772 : 8832 115288 619296 1725068 2524480 1591152
4745020609674 5154271942156 : 6336 87536 495544 1448400 2212856 1445244
```

## Replay recurrence

Use the `rival` oracle and the complete list of 59 banks from the [exact optimal-bank census](https://github.com/eliottcassidy2000/math/blob/0322201a6ae52af1069fd537860eca3373b99a77/research/heraclitus-gilbreath-all-optimal-fifteen-third-row-banks.md). The verification used 15,349 cached bank decisions over all eight intervals. Gate caching is optional: a known rival mismatch mask disqualifies every bank disjoint from it. A bank passing this filter is still checked by the exact oracle, so cached filtering cannot discard a valid path.

For each unordered pair of banks with XOR popcount 18, orient it once as A→B. Any shortest route has length 18 and must add the nine reads B\A and delete the nine reads A\B exactly once, with no outside move. A state is two nine-bit masks p,q of additions and drops already made. Its full bank mask is uniquely specified, and its cardinality is 15+popcount(p)−popcount(q). Give an invalid state polynomial zero and the destination polynomial one. Otherwise sum the successor polynomials for every remaining add or drop and multiply the sum by z if the current bank has size 17. Memoize on (p,q). The coefficients at the source are the table entries. For example this compact recurrence uses the verified `rival` function directly:
```js
function schedule(A,B,rival){
 const bits=x=>Array.from({length:43},(_,i)=>1n<<BigInt(i)).filter(t=>x&t);
 const plus=bits(B&~A),minus=bits(A&~B), memo=new Map();
 const full=(1<<plus.length)-1;
 function R(p,q,m,h){
   if(h<15||h>17||rival(m))return [];
   if(p===full&&q===full)return [1n];
   const key=(p<<plus.length)|q;
   if(memo.has(key))return memo.get(key);
   const out=[], shift=+(h===17);
   function add(P){
     for(let j=0;j<P.length;j++)if(P[j])out[j+shift]=(out[j+shift]??0n)+P[j]
   }
   if(h<17)plus.forEach((v,i)=>{if(!(p>>i&1))add(R(p|1<<i,q,m|v,h+1))});
   if(h>15)minus.forEach((v,i)=>{if(!(q>>i&1))add(R(p,q|1<<i,m&~v,h-1))});
   memo.set(key,out);return out
 }
 return Array.from(R(0,0,A,15),v=>v??0n)
}
```
Every state and transition can be interpreted as the reported reads of the same pinned-row inverse problem. No schedule is credited for passing just a projected residue test.
