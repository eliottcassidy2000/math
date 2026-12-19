# Gap-adapted packets save the square-root entropy loss

The [sharp leading cap-six entropy result](https://github.com/eliottcassidy2000/abstract-structures/blob/8f7033fd0f4f9bf104b8bc4983d4b44593068fb8/abstract-concepts/gilbreath-prime-valued-mod4-sharp-entropy.md) uses equal-mass packets and discards a whole packet whenever a prime can enter its low-input band. Instead, end the free packet just before the **next** probe. This gives, for any fixed odd base prime p and width n, a common first-cooling fiber of size
```
2^(n - O_p(n log log n / log n)).
```
The hot mask, full mod-4 row, histogram, first and last entries, and residual scalar for every uncooled prime probe are fixed. These are all-hot synthetic positive half-gap tapes, not starts realized by consecutive primes. No optimality for the second-order loss is asserted.

**Construction.** Fix an initial 2. Maintain that any still-surviving prime probe enters the next block at h−S>=2, with S the common mass of the consumed prefix. Indeed the initial 2 either cools the probe or subtracts 2, and the same holds for fixed runs of 2s. Let h_* be the least h>=S+2 for which p+2h is prime.

* If possible, spend a free packet of mass 8L with L=floor((h_*−S−2)/8), using any balanced word of L twos and L sixes. Reduce L if needed to fit the available width while reserving a final 2. No surviving prime probe enters with a value between 2 and 8L+1 inclusive. Every larger entrant simply subtracts 8L and never cools in the packet.
* When the next prime is within the low-input band, write y=h_*−S, so 2<=y<=9. A run of floor(y/2) twos cools that probe at a fixed site, and every survivor still has value h−S_new>=2. Thus at most four fixed cells suffice per charged prime. At the end, use fewer twos if truncated by the width; that can happen only once.

Each full fixed run consumes a distinct prime in a range bounded by p+12n+O(1). There is at most one free packet between consecutive fixed runs. Thus both the number K of free packets and the number of fixed cells are O_p(n/log n), by the elementary Chebyshev upper bound for prime counts. Only the fixed order of the packets, not their internal words, depends on p. If free packet sizes are 2L_i, use binom(2L_i,L_i)>=2^(2L_i)/(2L_i+1). The logarithmic binomial penalties sum to at most K log_2(1+n/K) by concavity, hence O_p(n log log n/log n). Positivity ensures synthetic tape realization via the adjacent-sum inverse. The improvement comes from charging a constant-size guard to each prime instead of discarding the whole neighboring interval.

```js
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
function plan(p,n){let S=2,w=1,h=1;const a=[[0,1]];while(w<n-1){
 while(h<S+2||!prime(p+2*h))h++;
 const L=Math.min(Math.floor((h-S-2)/8),Math.floor((n-1-w)/2));
 if(L>0){a.push([1,L]);S+=8*L;w+=2*L;continue;}
 const J=Math.min(Math.floor((h-S)/2),n-1-w);
 a.push([0,J]);S+=2*J;w+=J;
 }
 a.push([0,1]);return a;
}
function read(a,h){for(let k=0;k<a.length;k++){h=Math.abs(h-a[k]);if(h<=1)return [k];}return [-1,h]}
for(const [p,n] of [[11,100],[999983,200],[7,999],[97,1000],[101,3000]]){
 const a=plan(p,n);
 for(let mask=0;mask<16;mask++){
 let k=0;const x=a.flatMap(([f,L])=>!f?Array(L).fill(2):[...Array(L).fill(2),...Array(L).fill(6)]);
 const y=a.flatMap(([f,L])=>!f?Array(L).fill(2):++k&&(mask>>(k%4)&1)?[...Array(L).fill(6),...Array(L).fill(2)]:Array.from({length:2*L},(_,j)=>2+4*(j%2)));
 const S=x.reduce((z,h)=>z+h,0);if(x.length!==n||y.length!==n)throw Error("width");
 for(let h=1;h<=S+1;h++)if(prime(p+2*h)&&read(x,h).join()!==read(y,h).join())throw Error([p,n,h]);
 }
}
```
