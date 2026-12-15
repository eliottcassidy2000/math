# Exact XOR fault prices for cap-six wall certificates

The cap-six clock on a supplied row and parity yields a positive-instance certificate problem: check prescribed initial coordinates and certify at least one separator in every required interval. The [coordinate-only price](https://github.com/eliottcassidy2000/math/blob/22d5c0e7863e4a2d4ea1a89014fa7b90415bc24b/research/gilbreath_cap_six_wall_certificate_coordinate_fault_distance.md) pays separately to make each witness survive. Arbitrary fixed XOR reads can instead code the witnesses jointly.

**Theorem.** Let k be the minimum number of clean coordinate reads for a *specified safe row*, with its cap, parity and earlier wall check supplied. The minimum number of fixed XOR reads separating this reference row from all unsafe rows under e wrong replies and s known erasures is exactly the shortest length of a binary linear code of dimension k and distance at least D=2e+s+1. This does not require one bank to accept every other safe row. A separator indicator is a high bit or its complement once ordinary parity is supplied; a known affine offset has no effect on XOR costs or distances. Reads may be arbitrary XORs, not just contiguous intervals.

**Upper bound.** Take an optimal clean coordinate certificate. Encode its k bits by a linear distance-D code and query the codeword coordinates directly, as XORs of row high bits. Decode before checking the selected values. In particular no unsafe row can enter the reference decoding ball.

**Lower bound.** First include all forced initial coordinates P. Drop required intervals already hit by an actual separator in P. In the remaining intervals retain only *reference separator sites* not in P. In their common increasing order these retained sets are intervals; greedily stabbing by earliest right endpoint simultaneously extracts a pairwise disjoint family with as many members as the number of selected sites. On each extracted interval flip every actual separator, and independently allow any of the singleton flips in P. These k toggle vectors have nonempty disjoint supports. Applying any nonzero combination to the safe reference yields an unsafe row: a flipped singleton violates its mandatory value, and otherwise any chosen packed interval loses all its separators without gaining one. All perturbations stay in the supplied cap and ordinary parity. The restriction of any candidate linear read bank to the k-dimensional toggle span must send each nonzero vector to weight at least D, or a reference/unsafe pair can give the same report after faults and erasures. The restriction is therefore exactly a binary linear code of dimension k and distance at least D, even if the original decoder is nonlinear.

For one erasure the minimum is k+1 (one total XOR). For one wrong answer it is k+s₀, where s₀ is least with `k+s₀ ≤ 2^s₀−1`: radius-one Hamming balls give necessity and a parity-check matrix with distinct nonzero columns, including a standard basis, attains it. The same distance also handles two erased answers. With k=0 no reads are needed.

| Prime prefix | Supplied cap-six depth | Actual witness positions | One erasure | One wrong reply |
| --- | ---: | --- | ---: | ---: |
| 10,000 | 56 | 0, 2, 4, 6, 275 | 6 | 9 |
| 1,000,000 | 141 | 0, 2, 4, 23 | 5 | 7 |

Rows are indexed from the prime row at depth zero, and witness positions from the divided off-wall row at coordinate zero. For 10,000 primes, use the five coordinate reads and four XORs specified by little-endian masks 11,21,22,24 (the XOR of 0,2,6 is mask 11). For a million primes, use the four coordinated reads and masks 11,13,14: this is the binary [7,4,3] Hamming code. Both banks use distinct probes. Lower-bound packings are [0,0], [1,2], [3,4], [5,6], [7,279] for the first sample and [0,0], [1,2], [3,4], [5,23] for the second. The [million-prime clock](https://github.com/eliottcassidy2000/each-problem/blob/e191a1e7eef56032a68ebe0fbff791156b892a36/gilbreath/cap-six-wall-million-prime-prefix-four-witnesses.md) supplies the four-witness context. A cap estimate or parity computed from corrupted raw gaps is not protected by this certificate, and no infinite-prime cap or wall proof is claimed.

The same argument works for any witness hypergraph whose retained actual-separator sets have packing number equal to hitting number. Without that equality, code length at the packing number is a lower bound and code length at the hitting number is an upper bound.

### Replay of the two prime prefixes, packings, and read codes
```js
const N=15485863, composite=new Uint8Array(N+1), primes=[];
for(let p=2;p*p<=N;p++)if(!composite[p])for(let n=p*p;n<=N;n+=p)composite[n]=1;
for(let n=2;n<=N;n++)if(!composite[n])primes.push(n);
function sample(n){
 const a=Int32Array.from(primes.slice(1,n),(p,i)=>p-primes[i]);let len=a.length,t=1;
 while(true){
  if(a[0]!==1)throw Error("wall "+t);
  let capped=true;for(let i=1;i<len;i++)if(a[i]>6){capped=false;break;}
  if(capped)break;
  for(let i=0;i<len-1;i++)a[i]=Math.abs(a[i+1]-a[i]);len--;t++;
 }
 const b=Array.from(a.subarray(1,len),x=>x/2), q=Uint8Array.from(b,x=>x&1);
 for(let stride=1;stride<b.length;stride*=2)for(let i=0;i<b.length;i++)if(i&stride)q[i]^=q[i^stride];
 const odd=[];for(let i=0;i<b.length;i++)if(q[i])odd.push(i);odd.push(b.length);
 if(odd[0]!==0)throw Error("fixtures should have no forced initial bits");
 let max=0;const ints=[];
 for(let i=0;i+1<odd.length;i++){const j=odd[i],length=odd[i+1]-j;for(let l=max;l<length;l++)ints.push([l,l+j]);max=Math.max(max,length);}
 const S=Uint8Array.from(b,x=>+(x===1||x===2)), last=new Int32Array(b.length);
 for(let i=0,x=-1;i<b.length;i++){if(S[i])x=i;last[i]=x;}
 const hits=[], pack=[];
 for(const [l,u] of ints.sort((a,b)=>a[1]-b[1]))if((hits.at(-1)??-1)<l){
   const h=last[u];if(h<l)throw Error("missing witness");
   hits.push(h);pack.push([l,u]);
 }
 // Packs need only be disjoint after deleting non-separator sites.
 const used=new Set;for(const [l,u] of pack)for(let j=l;j<=u;j++)if(S[j]){if(used.has(j))throw Error("packing overlap");used.add(j);}
 const tags=hits.length===4?[3,5,6,7]:[3,5,6,9,14];
 const s=hits.length===4?3:4, masks=hits.map((_,i)=>1<<i);
 for(let j=0;j<s;j++)masks.push(tags.reduce((m,t,i)=>m|((t>>j&1)<<i),0));
 let d=masks.length;for(let m=1;m<1<<hits.length;m++){
  let weight=0;for(const query of masks){let v=m&query,bit=0;while(v){v&=v-1;bit^=1;}weight+=bit;}
  d=Math.min(d,weight);
 }
 if(d!==3||new Set(masks).size!==masks.length)throw Error("bad code");
 return {n,depth:t,last:primes[n-1],ints:ints.length,hits,pack,masks,d};
}
console.log(sample(10000));console.log(sample(1000000));
```
