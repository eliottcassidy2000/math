# Four million primes: the cap-six handoff and its sharp noisy interval cost

This extends the [three-million finite check](https://github.com/eliottcassidy2000/math/blob/7d9962bfa5cf0cb592aeb91cbe0fad6b14251287/research/gilbreath_three_million_cap_six_exact_frontier_and_shared_parity.md) and the [million-prime terminal-cut calculation](https://github.com/eliottcassidy2000/math/blob/f97ae966e5d953c4b61a40449e3a202e6d906d7b/research/weil_gilbreath_cap_six_wall_contiguous_xor_exact_fault_cut.md). Use one-based prime counts, depth zero for the primes, and zero-based coordinates on the off-wall divided row and its prefix boundaries.

The first four million primes end at 67,867,967. The first cap-six depth is still 161. With cap and parity supplied at that row, the optimal clean coordinate certificate is again five initial zero high bits followed by the two separators at 5 and 45. The leading 1 through the handoff and the supplied cap were checked directly, not derived from those seven reads.

**Exact distinct contiguous-XOR fault price.** For both the two-million and four-million fixtures, with e wrong reads and s known erasures and D=2e+s+1 between 2 and 8, the minimum is ceil(9D/2) reads: 9 for one erasure and 14 for one lie. These costs are for distinguishing the specified safe reference row from unrestricted unsafe cap-six rows of the same supplied parity.

Write the controlled bits as separator indicators, using the known parity to convert between them and high bits by fixed affine offsets. As usual a contiguous XOR read forms one edge in the graph on prefix boundaries. Under an erroneous candidate row, let A be the subset of prefix boundaries whose bits differ from the reference. The changed reads are exactly the edges in the cut of A. Distinguishing unsafe candidates under the fault budget is exactly requiring all their cuts to have size at least D.

The first five separator flags must be zero; equivalently the first six prefix boundaries must have equal colors in the changed row. Changing only one of these six boundaries defeats the initial condition; for boundary zero one can complement the entire disagreement vector to ground it without changing the cut. Boundary 6 is forced too, by a late interval that fails if only that boundary is toggled. Hence boundaries 0 through 6 each need degree at least D. The required late interval [7,174] has its terminal prefix range disjoint from these seven boundaries. Its two opposite-color terminal sets each induce an unsafe cut if toggled alone, costing at least 2D further incidences outside the forced boundaries. This gives the lower bound ceil(9D/2).

For the upper bound, late intervals all have both colors among selected sites (5,46) and (6,174), respectively. Select their union with boundaries 0 through 5, giving nine vertices. A D-edge-connected Harary graph with ceil(9D/2) edges exists for 2≤D≤8. Any early defect separates two selected initial vertices; any late defect separates some selected color pair in its interval. Thus the graph detects both mechanisms at the claimed distance. The witness-selection replay below is exact on each finite fixture. Seven coordinate reads may still be preferable on error-free input.

## Where supplied parity stops helping

At depth 141 the first interior cap failure is actually 12 at full-row coordinate 1,094,280, included for the first time at prime count 1,094,422. This reproduces the three-million report. The depth-141 parity trace nevertheless has no complete zero block aligned to 32 anywhere in the first four million-prime window. The latter test therefore cannot justify extrapolating the cap, even at this fixed finite scale.

More generally let c_i=(p_(i+2)−1)/2 mod 2 for the odd primes, indexed here with p_2=3. The divided off-wall row at depth d≥1 has parity D^d c with D the forward difference mod 2. Its left Pascal trace is Q_(t+d), where Q_j=(D^j c)_0 is the fixed-anchor trace. No bit of the tail is changed by taking a later integer handoff, only cropped. For both depths 141 and 161, the longest complete zero run in these windows is the same 24-zero run at absolute times 1,451,840–1,451,863, matching the [fixed-anchor rank replay](https://github.com/eliottcassidy2000/math/blob/b156bbe7021284588b618dda9ed27d92d4f73ebb/research/ramanujan_gilbreath_fixed_anchor_dyadic_prime_seams_20261215.md). There are 4 aligned zero blocks of length 16 and none of length 32 on the four-million depth-161 row. Neither the cap nor the absence of long gaps is extrapolated.

Transfer checks: the [Pascal phase split](https://github.com/eliottcassidy2000/abstract-structures/blob/bc8825ea034aa28457317c2c9ce4f50c5cbc1769/abstract-concepts/pascal-depth-parity-two-channel-span.md) changes which linear reads are available, not the raw source; the [Shiu impulse argument](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-shiu-dyadic-wall-impulses.md) guarantees recurrence on marked rails but not bounded gaps; the [normal-tape obstruction](https://github.com/eliottcassidy2000/each-problem/blob/6f29e77c5c84f371e3278d88882f807e1d7c2517/gilbreath/normal-seed-parity-cannot-price-fixed-anchor-pascal-gaps.md) rules out improving this to a gap proof from fixed-word frequencies alone.

## Replay

```js
console.log((function(){
const bounds=[10000,1000000,2000000,4000000], lim=68000000, sieve=new Uint8Array(lim+1);
for(let p=2;p*p<=lim;p++)if(!sieve[p])for(let j=p*p;j<=lim;j+=p)sieve[j]=1;
const P=new Int32Array(bounds.at(-1));for(let j=2,i=0;i<P.length&&j<=lim;j++)if(!sieve[j])P[i++]=j;
if(!P.at(-1))throw Error('sieve too short');
const a=new Int32Array(P.length-1);for(let i=0;i<a.length;i++)a[i]=P[i+1]-P[i];
function pas(q){for(let m=1;m<q.length;m*=2)for(let j=m;j<q.length;j+=2*m)for(let k=0;k<m&&j+k<q.length;k++)q[j+k]^=q[j+k-m];return q;}
function stats(b,full){
 const q=pas(Uint8Array.from(b,x=>(x>>1)&1)),N=q.length, result={N};
 let odd=[],zeroMax=0,za=-1, prev=-1;
 for(let i=0;i<N;i++)if(q[i]){odd.push(i);if(i-prev-1>zeroMax){zeroMax=i-prev-1;za=prev+1;}prev=i;}
 result.longestCompleteZeroRun=[zeroMax,za]; result.suffix=N-1-prev;
 result.aligned=[8,16,32,64].map(B=>{let c=0,first=-1,last=-1;for(let j=0;j+B<=N;j+=B){let any=0;for(let i=j;i<j+B;i++)any|=q[i];if(!any){if(first<0)first=j;last=j;c++;}}return [B,c,first,last];});
 if(!full)return result;
 if(!odd.length)throw Error('no odd time'); const initial=Array.from(b.subarray(0,odd[0]));if(initial.some(x=>x!==0))throw Error('early failure');result.initial=initial;
 odd.push(N);let mx=0, ints=[];
 for(let i=0;i<odd.length-1;i++){let j=odd[i],g=odd[i+1]-j;for(let l=mx;l<g;l++)ints.push([l,l+j]);mx=Math.max(mx,g);}
 const S=Uint8Array.from(b,x=>+(x===2||x===4)), C=new Int32Array(N+1), at=new Int32Array(N);
 for(let i=0,last=-1;i<N;i++){if(S[i])last=i;at[i]=last;C[i+1]=C[i]+S[i];}
 const sorted=ints.slice().sort((x,y)=>x[1]-y[1]), forced=new Set, clean=[];
 for(const [l,u] of sorted){let c=C[u+1]-C[l],p=at[u];if(!c)throw Error('unsafe');for(let x of [p,p+1])if(+ (x-1>=l&&x-1<=u&&S[x-1]===1)+ +(x>=l&&x<=u&&S[x]===1)===c && +(x-1>=l&&x-1<=u)+ +(x>=l&&x<=u)===c)forced.add(x);if((clean.at(-1)??-1)<l)clean.push(p);}
 const F=[...forced].sort((x,y)=>x-y), late=ints.find(([l,u])=>F.every(x=>x<l||x>u+1));
 const sel=[0,1].map(bit=>{const pts=[];for(const [l,u] of sorted)if((pts.at(-1)??-1)<l){let j=u+1;while(j>=l&&(C[j]&1)!==bit)j--;if(j<l)throw Error('color');pts.push(j);}return pts;});
 return {...result,forced:F,late:late??null,clean,sel,intervals:ints.length};
}
const done=new Set,out=[];
for(let d=1;done.size<bounds.length||d<=141;d++){
 const L=P.length-d;
 if(a[0]!==1)throw Error('wall '+d);
 let i=1;while(i<L&&a[i]<=6)i++;
 for(let n of bounds)if(!done.has(n)&&i>=n-d){out.push({n,d,last:P[n-1],...stats(a.subarray(1,n-d),true)});done.add(n);}
 if(d===141)out.push({n:P.length,d,fixed:true,firstAboveSix:i, height:a[i],...stats(a.subarray(1,L),false)});
 for(let j=0;j<L-1;j++)a[j]=Math.abs(a[j+1]-a[j]);
}
return out;
})());
```
