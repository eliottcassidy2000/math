# Gilbreath: sparse Pascal audits on a supplied cap-six row

Read a *guard* on the parity trace instead of reading the whole trace. On genuine prime prefixes this certifies the finite late wall using roughly twice the square root of the row length in arbitrary XOR reads. The cap and leading 1 at the entry row are still supplied. The reads concern the cap-six row, not raw prime gaps.

## Split the wall at a certified odd time

Let the row be (1,2b_0,...,2b_(M−1)), with 0≤b_i≤3. Mark a separator where b_i is 1 or 2; its indicator is the XOR of the two bits of b_i. Write q_t for the parity of the t-fold off-wall apex. Thus q_t is the XOR of low bits at submasks of t, and the trace coordinates q_t are independent linear coordinates on the low-bit tape.

The [cap-six clock](https://github.com/eliottcassidy2000/math/blob/137b4337052c2529b90f9eba5bb7642e342ab412/research/gilbreath_anchored_cap_six_pascal_block_clock_20261215.md) requires, in a block beginning at an odd time j, a separator in [i,i+j] for each 0≤i<block length. These intervals are exactly the inputs to the Boolean subset transform for the high bits: vanishing of all high bits in that block is equivalent to vanishing of that prefix before the triangular transform. Before the first odd time, the high bits of the original prefix must be zero.

1. Read q_0,...,q_T with q_T=1. For t<T, certify only the usual initial high bits and early interval witnesses. At each offset i only the first block of length >i matters: later blocks give wider intervals with the same left endpoint.
2. Read one separator at s≤T (or reuse it if already known). Put B=s+1.
3. Read only a chain of odd times T=j_0<j_1<...<j_K with adjacent differences ≤B and M−j_K≤B. Every actual odd-time block that begins at or after T then has length ≤B, since any additional odd times merely split a chain block. For its intervals, i≤B−1=s≤T≤j≤i+j, so the single separator s hits every one.

The selected tail XORs certify the run bound for all unknown parity tapes consistent with their answers. They do not assume that unqueried bits match the prime reference. The mathematical task here is certifying a reference, not computing every answer on unknown input. The [earlier full-parity certificate](https://github.com/eliottcassidy2000/each-problem/blob/e191a1e7eef56032a68ebe0fbff791156b892a36/gilbreath/cap-six-wall-million-prime-prefix-four-witnesses.md) charges for four high bits at one million primes, but supplies every low bit for free; the comparison here is with reading that full trace when it is not free.

## Exact price of the chosen tail guard

For fixed T, s and the reference, repeatedly take the last actual odd time within the next B slots. This minimizes chain length: each step reaches at least as far as the same number of steps in any alternative chain. In fact K is optimal even among arbitrary fixed XORs for certifying this *tail guard*, with the prefix through T held fixed. Consider the length-B interval starting just after each of the first K greedy odd times. Its last reference odd site is the next greedy time. These K intervals therefore have disjoint nonempty supports after retaining only reference odd sites. Independently flip every reference odd site in any of those supports. Every nonzero combination puts a length-B zero window into the tail and fails the guard. The K toggle vectors, transported by the inverse Pascal transform, yield a K-dimensional linear test subspace. Fewer than K fixed XORs cannot distinguish the reference from all these offsets, even with a nonlinear decoder. This lower bound is for the run guard, not for wall certification by every possible method.

A strategy paying for the entire prefix through T and an odd chain of this kind has at least T+1+K low-bit reads with M−T≤(K+1)(T+1). In particular its price is at least 2√(M+1)−2. The finite fixtures are close to this architecture-specific floor; this neither bounds the longest actual prime parity gap uniformly nor asserts that these certificates always exist at that cost.

## At cap four the entire parity cost collapses

In the divided alphabet {0,1,2}, the [cap-four clock](https://github.com/eliottcassidy2000/math/blob/779d62f24d013d275d1a0890bd34c975b45e564a/research/ramanujan_gilbreath_anchored_cap_four_exact_wall_clock_20261215.md) says that the wall survives exactly when the first nonzero symbol is 1, or the tape is zero. For a safe reference whose first 1 is at k, read the k earlier high bits (all zero) and the low bit at k (one). Even if an earlier 1 went unreported, the first nonzero cannot be 2. This costs exactly k+1 fixed XORs, with no parity supplied: take k independent toggles from 0 to 2 before k and a further toggle from 1 to 2 at k (flip both bits there). Every nonempty combination is unsafe. This also proves the exact fault price as the minimum length of a binary linear code of dimension k+1 and distance 2e+s+1 for e lies and s known erasures, by the same restriction argument used for [packed wall witnesses](https://github.com/eliottcassidy2000/math/blob/fadb096163e5af5f01b56cbce0e051a5cc6f4a45/research/nemenyi_gilbreath_cap_six_wall_xor_certificate_exact_code_length.md). Encode the k+1 sufficient bits for the upper bound.

In the [five-million-prime cap-four replay](https://github.com/eliottcassidy2000/math/blob/af327b694ff62e649212d1824721c5bbb4390e86/research/gilbreath_cap_four_five_million_prime_prefix_and_all_prefix_certificates.md), the depth-161 divided seed starts 0,0,0,0,0,1,1. With no supplied parity the exact price is therefore six clean, seven for one erasure, or ten for one lie. This also holds at two, three, and four million at depth 161: all these rows are literal prefixes of the same row. The larger counts below deliberately test the cap-six-only certificate, which does not use the stronger cap-four promise.

## Consecutive-prime replay

The entry depth is the first row with off-wall cap six. Before entry the replay verifies the leading 1 by direct folds. Published counts include early low and high reads, the marked separator, and late parity probes. The replay searches two natural separator choices for each odd T (last known early witness or rightmost available one); the totals are upper bounds for the wall and not claimed globally optimal.

| Primes | Last prime | Depth | T=s | Late parity reads | All reads under cap six |
|---:|---:|---:|---:|---:|---:|
| 10000 | 104729 | 56 | 97 | 101 | 204 |
| 1000000 | 15485863 | 141 | 987 | 1011 | 2004 |
| 2000000 | 32452843 | 161 | 1385 | 1442 | 2836 |
| 4000000 | 67867967 | 161 | 1991 | 2007 | 4007 |

```js
const N=67867967,B=new Uint8Array(N+1),P=[];
for(let i=2;i*i<=N;i++)if(!B[i])for(let j=i*i;j<=N;j+=i)B[j]=1;
for(let i=2;i<=N;i++)if(!B[i])P.push(i);
function run(n) {
 const a=new Int32Array(n-1);for(let i=0;i<n-1;i++)a[i]=P[i+1]-P[i];
 let len=a.length,t=1;
 for(;;){if(a[0]!==1)throw Error("early failure");let cap=true;for(let i=1;i<len;i++)if(a[i]>6){cap=false;break;}if(cap)break;
 for(let i=0;i<len-1;i++)a[i]=Math.abs(a[i]-a[i+1]);len--;t++;}
 const b=Uint8Array.from(a.subarray(1,len),v=>v/2),M=b.length,q=b.map(v=>v&1),odd=new Int32Array(M),sep=new Int32Array(M);
 for(let h=1;h<M;h*=2)for(let j=0;j<M;j++)if(j&h)q[j]^=q[j^h];
 const init=q.indexOf(1);if(init<0||b.slice(0,init).some(x=>x>1))throw Error("initial block");
 let z=-1,s=-1;for(let j=0;j<M;j++){if(q[j])z=j;if(b[j]===1||b[j]===2)s=j;odd[j]=z;sep[j]=s;}
 let best={reads:M},j0=init,r=0,hits=[],last=-1;
 for(let T=init+1;T<M&&T+1<best.reads;T++)if(q[T]){
   for(let l=r;l<T-j0;l++)if(last<l){last=sep[l+j0];if(last<l)throw Error("bad early block");hits.push(last);}
   r=Math.max(r,T-j0);j0=T;
   // Try the rightmost available separator, and the rightmost already-read one.
   for(const s of new Set([sep[T],last]))if(s>=0){
     let K=0,j=T;
     while(j+s+1<M&&T+1+K<best.reads){const k=odd[j+s+1];if(k<=j){K=Infinity;break;}j=k;K++;}
     let reads=T+1+K+init+hits.length+Number(s!==last);
     if(reads<best.reads)best={reads,T,s,tail:K,hits:hits.slice()};
   }
 }
 return {n,lastPrime:P[n-1],depth:t,M,init,best};
}
for(const n of [10000,1000000,2000000,4000000])console.log(run(n));
```

## Stronger advancing-separator observer

The one-mark audit above is not the best available audit under cap six. The [advancing odd-time / separator certificate](https://github.com/eliottcassidy2000/math/blob/e29a91611135d997566ffb7dbc76ab07301ffda9/research/heraclitus_gilbreath_joint_odd_separator_fibonacci_certificate_20261215.md) uses 31 reads at one million in its named-observer model. It grows both indices instead of keeping a single late separator. The cap-four exact bit costs above are a different, stronger cap promise.
