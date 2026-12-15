# Fixed coordinate cost versus witness cost for the cap-six wall

Start with the [cap-six clock](https://github.com/eliottcassidy2000/math/blob/137b4337052c2529b90f9eba5bb7642e342ab412/research/gilbreath_anchored_cap_six_pascal_block_clock_20261215.md) and [the positive certificate](https://github.com/eliottcassidy2000/each-problem/blob/e191a1e7eef56032a68ebe0fbff791156b892a36/gilbreath/cap-six-wall-million-prime-prefix-four-witnesses.md). This treats the supplied parity and cap as promises, but asks for a single preselected coordinate bank that must also detect every unsafe capped alternative. The bank is not allowed to use the actual unknown high bits when choosing its coordinates.

Divide the even off-wall row by two, giving X_i in {0,1,2,3}, with parity p_i supplied. Let q be its left Pascal diagonal. If the first odd time is j0, then p_i=0 for i<j0 by triangular inversion. These j0 entries must be zero rather than two, so they are forced nonseparators. As usual a separator is a position holding 1 or 2; for each remaining coordinate its separator bit may be independently either zero or one while preserving supplied parity and cap.

For each odd-time block starting at j of length l, the remaining checks are intervals [i,i+j], 0<=i<l, which must contain a separator. For each i take only the earliest j giving such an interval. Remove the initial forced nonseparators from those intervals and retain only inclusion-minimal intervals. If an interval is empty, safety is impossible and no reads are needed. Otherwise the exact fixed coordinate cost is

    j0 + size of union of the inclusion-minimal residual intervals.

Sufficiency follows by evaluating the interval conditions. For necessity, each initial coordinate is essential, by flipping it alone from a safe word. For a coordinate x of a minimal residual interval I, declare every coordinate outside I a separator and every coordinate inside I a nonseparator. Every other minimal interval meets the complement of I, so only I fails. Flip x alone to fix I, giving two inputs differing only there, with different outcomes. This proves necessity for *any* decoder using fixed individual coordinates. If there are no odd times, only the initial forced-zero test remains.

By contrast one signed sum per minimal interval suffices as a fixed bank of aggregate reads: writing X_i=p_i+2h_i, the separator bit is p_i+(1-2p_i)h_i. The sum is positive exactly when the interval is hit. The initial forced-zero prefix can be tested by one ordinary nonnegative sum when nonempty. Thus the choice is not between full recovery and guessing: a short fixed aggregate bank directly reads the decision. Its number of reads is an upper bound, not a minimum for arbitrary aggregate queries.

## Exact actual-prime examples

Fold the actual prime gap row from prime 2 to its first checked cap-six row. Only then treat its parity as fixed.

| Prime count | Cap-six depth | Initial zero prefix | Minimal residual intervals | Fixed individual reads | Fixed aggregate upper bound | Positive coordinate certificate |
|---:|---:|---:|---:|---:|---:|---:|
| 10000 | 56 | 0 | 14 | 2835 | 14 | 5 |
| 100000 | 92 | 1 | 17 | 95074 | 18 | 5 |
| 1000000 | 141 | 0 | 22 | 895376 | 22 | 4 |
| 2000000 | 161 | 5 | 20 | 1451703 | 21 | 7 |

The first-million positive certificate uses positions 0,2,4,23. These certify this row, but must not be mistaken for a four-coordinate bank that would decide safety of all rows with the same parity. The separating counterexamples have supplied cap and parity; they need not come from primes. This checks finite walls, not infinite Gilbreath or a fixed-anchor parity gap bound.

## Replay

```js
const n = +(process.argv[2] || 1000000);
const lim = n < 6 ? 20 : Math.ceil(n*(Math.log(n)+Math.log(Math.log(n))));
const s=new Uint8Array((lim>>1)+1), a=new Int32Array(n-1);
for(let p=3;p*p<=lim;p+=2)if(!s[p>>1])for(let k=p*p;k<=lim;k+=2*p)s[k>>1]=1;
let prev=2,c=1;
for(let p=3;p<=lim&&c<n;p+=2)if(!s[p>>1]){a[c++-1]=p-prev;prev=p;}
if(c!==n)throw Error("sieve bound");
let L=a.length,d=1;
for(;;){if(a[0]!==1)throw Error("early wall failure");
 let h=0;for(let i=1;i<L;i++)if(a[i]>h)h=a[i];if(h<=6)break;
 for(let i=0;i+1<L;i++)a[i]=Math.abs(a[i]-a[i+1]); L--;d++;}
const X=Uint8Array.from(a.subarray(1,L),x=>x/2), q=X.map(x=>x&1);
for(let k=1;k<q.length;k*=2)for(let off=k;off<q.length;off+=2*k)
 for(let j=off;j<Math.min(off+k,q.length);j++)q[j]^=q[j-k];
const odd=[];for(let i=0;i<q.length;i++)if(q[i])odd.push(i);odd.push(q.length);
const init=odd[0],last=new Int32Array(X.length);
for(let i=0,r=-1;i<X.length;i++){
 if(i<init&&X[i]!==0)throw Error("initial failure");
 if(X[i]===1||X[i]===2)r=i; last[i]=r;}
let max=0, high=-1, fixed=init, left=-1, minimal=0, hits=[];
for(let k=0;k+1<odd.length;k++){
 let j=odd[k], l=odd[k+1]-j;if(l<=max)continue;
 for(let i=max;i<l;i++){
  let lo=Math.max(i,init),hi=i+j;if(lo===left)continue;
  left=lo;minimal++; fixed+=hi-Math.max(high,lo-1);high=hi;
  if((hits.at(-1)??-1)<lo){if(last[hi]<lo)throw Error("late wall failure");hits.push(last[hi]);}
 }max=l;
}
console.log({n,prev,d,init,minimal,fixed,aggregate:minimal+ +(init>0),positive:init+hits.length,hits});
```
