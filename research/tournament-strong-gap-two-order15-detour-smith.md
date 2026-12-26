# A further strong gap-two detour at order 15, with exact endpoint Smith certificates

The [9→11 detour](https://github.com/eliottcassidy2000/each-problem/commit/96ce9de09874489087419c103fa859c257d19b77) keeps the marked arc 01 and the anti-pair involution, while allowing other physical contacts to change. The subsequent 13-site witness with lower H=371965 has outmasks [3744,2477,2625,2933,7879,276,2851,2668,3221,290,6894,544,3055], changing just the first two to 3746,2476 gives H=371967. We take its named 11-site complement W after deleting 01, keep all its arcs, extend it by a new anti-pair, and allow the marked pair's incoming mask to be chosen afresh, following the exact endpoint-complement quadratic ledger. This is an extension of the physical complement, not an induced extension of either full 13-site tournament.

**Result.** There are four strong gap-two representatives in this exact bank of 4096 extensions of W × 8192 port masks, modulo replacing the port mask by its mate. This is 33,554,432 labeled settings or 16,777,216 representatives under mate swap. There are two additional *nonstrong* representatives. The four strong representatives fall into two new pairs of counts, interchanged by relabeling the new anti-pair:
    lower H    upper H    extension code   incoming mask
    33678675   33678677   2633             4255
    33678675   33678677   953              2207
    38735965   38735967   1891             1333
    38735965   38735967   2348             1333

Example out-neighbor masks:
    [15746,9404,2625,27509,32453,277,11043,10860,19606,8483,15084,546,27630,18724,3815]
Reversing 01 changes the first two to 15744,9405 and leaves every other arc fixed. Both boards are strong and self-converse under (01)(23)(45)(67)(9 10)(11 12)(13 14), fixing 8. In the second count family one representative is
    [27434,2792,19011,19316,16071,8468,27425,2669,19606,24864,6895,16928,19439,7566,9394]
and the reversed first masks are 27432,2793. The lower counts both end in 5, so neither pair is a twin-prime count pair. This is a new finite strong gap-two detour, not an infinite construction.

## Endpoint contrast and exact odd-prime rigidity

For the extended W of order 13, e_i(S) denotes endpoint counts and P is the anti-permutation of W. Define D_ij=Σ_S e_i(S)e_j(τ(W\S)), E_i=e_i(W), l=2E+D1. D is symmetric. For incoming mask I the mate's incoming mask is J=τ(W\I). Put Q(I)=2 Σ_(i∈I)E_i+Σ_(i,j∈I)D_ij. The actual flip count is Q(J)−Q(I) for initial arc 0→1: partition a Hamilton path using adjacent 01 by its nonempty prefix/suffix sites, and reverse the suffix by τ to count its terminal witnesses. Empty prefix and suffix supply 2E. All other paths cancel. Q for all masks is computed by its exact quadratic subset recurrence, not full H enumeration at each port.

The coherent/split bilinear ledger is also valid at all four hits. Set x=2 1_I−1, u=(x+Px)/2, v=(x−Px)/2, B=PDP−D. The exact 2ΔH=u^T[Bv−(l+Pl)] is 4. First count family has seven coherent and six split sites; second has five coherent and eight split. The **complete skew Smith receipts** for K=(B/2)P are respectively
    nonzero elementary skew factors: (1,1,1,1,1,4)
    nonzero elementary skew factors: (1,1,1,1,2,2).
Each entry occurs twice in the ordinary Smith form, with one extra zero. Thus B/2 has ranks 10 and 8 mod 2, but BOTH have maximal rational rank and maximal rank at every odd prime. These two successful strong cores are not low-rational-rank phenomena, nor odd-prime defects. The gcd of the full 12-principal Pfaffian bank is 4 for both, although their smaller Pfaffian divisors distinguish them.

We compute the complete gcd of Pfaffians of each even cardinality using subset recursion. The resulting chains for sizes 0,2,...,12 are [1,1,1,1,1,1,4] and [1,1,1,1,1,2,4]. By the unimodular congruence skew Smith form for alternating integer matrices, these Pfaffian ideals give the elementary skew factors by consecutive quotients. The explicit division by 2 is exact, confirmed at every entry. The actual coherent and split integer signs are retained, rather than only these Smith invariants.

## Exact replay

All 4096 complement extensions, all 8192 scores per extension; half the masks are selected by I<J (no fixed mask because τ fixes the root). All four strong cases have independent full Hamilton DP verification. Integers in the W endpoint table fit Int32 (each endpoint count ≤12!); all quadratic and full 15-site counts are below 15!<2^53, so Float64 arithmetic is exact.

```js

const base=[656,733,1969,69,712,667,805,72,1723,136,763],tau=[1,0,3,2,5,4,6,8,7,10,9,12,11];
const n=13,N=1<<n,all=N-1,idx=new Uint8Array(N), tr=new Uint16Array(N);
for(let i=0;i<n;i++)idx[1<<i]=i;
for(let s=1;s<N;s++){let b=s&-s;tr[s]=tr[s^b]|1<<tau[idx[b]]}
function ext(code){let A=[...base,0,0];function edge(i,j,f){if(f)A[i]|=1<<j;else A[j]|=1<<i}
for(let i=0;i<11;i++){let f=code>>i&1;edge(11,i,f);edge(12,tau[i],!f)}edge(11,12,code>>11&1);return A}
function dp(A){const n=A.length,N=1<<n,D=new Int32Array(N*n),idx=new Uint8Array(N);for(let i=0;i<n;i++){idx[1<<i]=i;D[(1<<i)*n+i]=1}for(let s=1;s<N;s++){let x=s,off=s*n;while(x){let b=x&-x;x^=b;let i=idx[b],v=D[off+i];if(!v)continue;let r=A[i]&~s;while(r){let c=r&-r;r^=c;D[(s|c)*n+idx[c]]+=v}}}return D}
function H(A){let n=A.length,N=1<<n; // n15 total safe but endpoint could theoretically >2^31; actual check via Float64
const D=new Float64Array(N*n),idx=new Uint8Array(N);for(let i=0;i<n;i++){idx[1<<i]=i;D[(1<<i)*n+i]=1}for(let s=1;s<N;s++){let x=s,off=s*n;while(x){let b=x&-x;x^=b;let i=idx[b],v=D[off+i];if(!v)continue;let r=A[i]&~s;while(r){let c=r&-r;r^=c;D[(s|c)*n+idx[c]]+=v}}}return D.slice(-n).reduce((a,b)=>a+b,0)}
function make(W,I){const J=tr[all^I],A=[2,0,...W.map(a=>a<<2)];for(let i=0;i<n;i++){if(I>>i&1)A[i+2]|=1;else A[0]|=1<<(i+2);if(J>>i&1)A[i+2]|=2;else A[1]|=1<<(i+2)}return A}
function strong(A){let n=A.length,all=(1<<n)-1;for(let inv=0;inv<2;inv++){let v=1;while(v!==all){let u=v;for(let i=0;i<n;i++)if(v>>i&1)u|=inv?all^(A[i]|(1<<i)):A[i];if(u===v)return false;v=u}}return true}
function ledger(W){
let E=dp(W),D=new Float64Array(n*n);for(let s=1;s<N-1;s++){let t=tr[all^s];if(s>t)continue;let r=s;while(r){let b=r&-r;r^=b;let i=idx[b],x=E[s*n+i];if(!x)continue;let y=t;while(y){let c=y&-y;y^=c;let j=idx[c],v=x*E[t*n+j];D[i*n+j]+=v;D[j*n+i]+=v}}}
let Q=new Float64Array(N);for(let s=1;s<N;s++){let b=s&-s,i=idx[b],r=s^b,d=2*E[all*n+i]+D[i*n+i];let x=r;while(x){let c=x&-x;x^=c;d+=2*D[i*n+idx[c]]}Q[s]=Q[r]+d}return Q}

let hits=[],non=0;
for(let code=0;code<4096;code++){
 let W=ext(code),Q=ledger(W);
 for(let I=0;I<N;I++){let J=tr[all^I];if(I>J)continue;let g=Q[J]-Q[I];if(Math.abs(g)!==2)continue;
  let A=make(W,I),B=A.slice();B[0]^=2;B[1]^=1;
  if(!strong(A)||!strong(B)){non++;continue}
  let h=H(A),h2=H(B);if(h2-h!==g)throw Error("contrast");
  hits.push({code,I,g,h,h2,A});
 }
}
if(non!==2||hits.length!==4)throw Error("hits")
let rows=hits.map(h=>[h.code,h.I,h.h,h.h2]);
if(JSON.stringify(rows)!=="[[953,2207,33678675,33678677],[1891,1333,38735965,38735967],[2348,1333,38735965,38735967],[2633,4255,33678675,33678677]]")throw Error("ledger");
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
for(let h of hits){
 let W=ext(h.code),Q=ledger(W),E=dp(W);
 let D=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?Q[1<<i]-2*E[all*n+i]:(Q[(1<<i)|(1<<j)]-Q[1<<i]-Q[1<<j])/2));
 let K=D.map((r,i)=>r.map((v,j)=>BigInt((D[tau[i]][j]-D[i][tau[j]])/2)));
 if(K.some((r,i)=>r.some((x,j)=>x!==-K[j][i])))throw Error("not skew");
 let memo=new Map([[0,1n]]);
 function pf(s){if(memo.has(s))return memo.get(s);let b=s&-s,i=idx[b],r=s^b,v=0n,sgn=1n,x=r;while(x){let c=x&-x;x^=c;v+=sgn*K[i][idx[c]]*pf(r^c);sgn=-sgn}memo.set(s,v);return v}
 let gs=Array(7).fill(0n);gs[0]=1n;
 for(let s=1;s<N;s++){let x=s,k=0;while(x){x&=x-1;k++}if(k%2===0)gs[k/2]=gcd(gs[k/2],pf(s))}
 if(gs.join()!==(h.h===33678675?"1,1,1,1,1,1,4":"1,1,1,1,1,2,4"))throw Error("Smith");
 let B=K.map((r,i)=>r.map((x,j)=>Number(2n*r[tau[j]])));
 let l=D.map((r,i)=>2*E[all*n+i]+r.reduce((s,x)=>s+x,0)),x=Array.from({length:n},(_,i)=>2*(h.I>>i&1)-1),u=x.map((a,i)=>(a+x[tau[i]])/2),v=x.map((a,i)=>(a-x[tau[i]])/2);
 let g=u.reduce((s,a,i)=>s+a*(B[i].reduce((z,b,j)=>z+b*v[j],0)-l[i]-l[tau[i]]),0);
 if(g!==2*h.g)throw Error("bilinear");
}
```

## Cross-theme connections

- [Coherent/split Fano ladders](https://github.com/eliottcassidy2000/each-problem/commit/cc547441a17600db0d717350198380db3eb579f2) separate actual paired channels rather than treating a scalar Walsh coefficient as a physical choice. Here both port families require named mixed channels.
- [Tile-diagonal classes](https://github.com/eliottcassidy2000/math/commit/9ca37b535e335deca68965cbe6315dccf5f8f483) and [hidden simplex statistic](https://github.com/eliottcassidy2000/math/commit/b008077496de00639004bad5fdc31b2d822586f5) keep the retained involution and physical port classification separate.
- [No intact-module preservation of gap two](https://github.com/eliottcassidy2000/each-problem/commit/936216c44aae215e539d4b9a633c1625c6c68ce8) is not contradicted: our port rewiring changes the actual old contacts.
- [Singular paired Collatz lifts](https://github.com/eliottcassidy2000/math/commit/10d892139af6cdf936ae5b35fbcad7489f469dbe) similarly distinguish full rational rank from finite-prime degeneracy, not a theorem identifying Collatz cycles and tournament paths.
