# Exact inverse-Pascal reserves without enumerating the boundary seeds

[Weil's inverse-Pascal reserve](https://github.com/eliottcassidy2000/math/blob/ad7d94d2e5656c2bc4ecfb831ce00c05db9f3d43/research/weil-gilbreath-exact-pascal-inverse-prefix-reserve.md) minimizes the number of ones in a marked binary tail over all initial seeds. Its power-of-two shortcut extends to **every depth**: one dyadic recursion solves the weighted periodic kernel, with no exponential Walsh bank. [Shannon independently obtained the half-size decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/21d1744c51cf03752dc72097ac38f5148d25dbb9/abstract-concepts/gilbreath-binary-aftershock-cap-one-pascal-decoder.md) and the same fourteenth cut. This version also factors the particular inverse and replays larger budgets on a second prime prefix. It computes the same exact relaxation of the integer evolution, not a different arithmetic test.

## Two exact folding rules

For a strip of length L and depth k, return zero if L≤k. Otherwise let P be the least power of two ≥max(1,k), write x for the backward shift, and choose one inverse word z with the first k bits zero. The difference of any two inverse words solves the homogeneous (1+x)^k recurrence. Each homogeneous word extends uniquely infinitely to the right by that recurrence; multiplying by (1+x)^(P−k) shows that it has period P. Conversely, if its period-vector polynomial c is annihilated by (1+x)^k in F₂[x]/(1+x^P), it gives a homogeneous word. So the allowed period vectors are exactly those divisible by (1+x)^r, r=P−k, including the zero vector. This description also covers k=0.

Aggregate the cost of setting each periodic correction bit to 0 or 1 by adding across its congruence lane in z. Minimize the sum of these costs on the ideal (1+x)^r. Write the period polynomial as a+x^m b, m=P/2. If r≤m, reduction modulo (1+x)^m=1+x^m leaves a+b, so constrain only that XOR. Each pair of bit costs is replaced by the minimum cost of realizing parity 0 or 1. If r>m, first a=b is forced; then the remaining requirement is (1+x)^(r−m)|b. Replace the pair by the sums for the two equal choices. In both cases halve the period and recurse. For r=0 choose every bit independently; for r=P all are zero. This takes O(P) operations on the lane costs.

The particular word also has a fast exact computation. Zero-pad the forcing word at positions below k. In the truncated formal power series ring,
```
(1+x)^(-k) = (1+x)^(P−k)/(1+x^P).
```
The denominator is inverted by cumulative XOR along P-lanes. The numerator is the product of dyadic shifts (1+x^(2^j)) for the set bits of P−k, each applied in place from right to left. Thus the entire reserve takes O(L(1+log(k+1))) time and O(L+P) space. The greedy stage test can binary-search the earliest qualifying prefix because a shorter word is the restriction of each longer inverse word. At k a power of two, r=0 and this reduces to the published independent-lane minimum.

This is a concrete middle ground between [the one-step summaries that fail to close under future folds](https://github.com/eliottcassidy2000/math/blob/13e8a456773c5bcc28d991a14b412f5d9ca23597/research/ramanujan-gilbreath-aftershock-two-read-delayed-nonclosure.md) and full enumeration of all binary continuations. Keep the registered lane costs, then fold a pair only after deciding whether its XOR or equality is the preserved constraint. The comparison with XOR tournament tiles is exact at this two-input interface; no tournament symmetry predicts the next prime gap.

## Two genuine starting prefixes

A full-gap cap constrains all upcoming trial gaps; it is not inferred from the prefix. The final column records the actual consecutive-prime continuation for comparison. “Next reserve” is the relaxed minimum at the first unsuccessful step, not a counterexample to the wall or a claim that a longer certificate is impossible.

| Start prime | Full-gap cap | Certified appends | Last cut (zero-based) | Next reserve | Actual block max gap |
|---:|---:|---:|---:|---:|---:|
| 38873 | 36 | 57 | 4042 | 0 | 42 |
| 38873 | 72 | 38 | 4027 | 9 | 32 |
| 38873 | 128 | 25 | 4016 | 17 | 32 |
| 38873 | 256 | 14 | 3945 | 52 | 26 |
| 84047 | 36 | 92 | 8054 | 11 | 42 |
| 84047 | 72 | 69 | 8106 | 1 | 40 |
| 84047 | 128 | 46 | 8009 | 45 | 36 |
| 84047 | 256 | 26 | 7892 | 106 | 36 |

At 38,873 the previous 13 cuts agree with Weil's report. Cut 3,945 certifies a fourteenth append at cap 256, without changing the relaxation. At 84,047 the same cap gives 26 appends. The 57 and 92 trial blocks at cap 36 are not claims about the actual continuations: their maxima are 42. No uniform arithmetic control or Gilbreath proof is claimed.

## Replay

Compared the decoder against literal seed enumeration on all 9,216 pairs of short strips (length 1–9) and depths (0–L), then ran the genuine-prime replay.
```js
function reserve(a,k,at=0,stop=a.length){
 const L=stop-at;if(L<=k)return 0;
 let P=1;while(P<k)P*=2;
 const z=new Uint8Array(L),w=Array.from({length:P},()=>[0,0]); 
 for(let i=k;i<L;i++)z[i]=a[at+i];
 for(let i=P;i<L;i++)z[i]^=z[i-P];
 for(let s=1,r=P-k;r;r>>=1,s*=2)if(r&1)
  for(let i=L-1;i>=s;i--)z[i]^=z[i-s];
 for(let i=0;i<L;i++)w[i%P][z[i]^1]++;
 function dec(w,r){let m=w.length;if(!r)return w.reduce((s,[a,b])=>s+Math.min(a,b),0);if(r===m)return w.reduce((s,[a])=>s+a,0);let n=m/2;
  const v=w.slice(0,n).map(([a,b],i)=>{const[c,d]=w[n+i];return r<=n?[Math.min(a+c,b+d),Math.min(a+d,b+c)]:[a+c,b+d];});
  return dec(v,r<=n?r:r-n);
 }
 return dec(w,P-k);
}
function brute(a,k){
 let best=Infinity,L=a.length;for(let seed=0;seed<2**Math.min(k,L);seed++){let z=[],v=0;for(let i=0;i<L;i++){let b=i<k?seed>>i&1:a[i];if(i>=k)for(let j=k;j>0;j=(j-1)&k)b^=z[i-j];z[i]=b;v+=b;}best=Math.min(best,v);}return best;
}
function primes(M){let s=new Uint8Array(M+1),p=[];for(let i=2;i<=M;i++)if(!s[i]){p.push(i);for(let j=i*i;j<=M;j+=i)s[j]=1;}return p;}
function edge(P,M=P+2000){const p=primes(M);const end=p.indexOf(P);let a=[1],wall=1;for(let i=3;i<=end;i++){let b=[(p[i]-p[i-1])/2];for(const u of a)b.push(Math.abs(u-b.at(-1)));wall=Math.abs(wall-2*b.at(-1));a=b;}
 let at=a.findLastIndex(x=>x>1)+1;return {b:a.slice(at),wall,at,H:Math.max(...a),gaps:p.slice(end+1,end+151).map((t,j)=>t-p[end+j])};
}
function cuts(b,H){let a=0,cs=[];for(let k=0;k<b.length;k++){if(reserve(b,k,a)<H-1)return {cuts:cs,last:reserve(b,k,a)};let l=a+1,r=b.length;while(l<r){let c=(l+r)>>1;if(reserve(b,k,a,c)>=H-1)r=c;else l=c+1;}cs.push(l-1);a=l-1;}return {cuts:cs};}
for(let L=1;L<=9;L++)for(let n=0;n<(1<<L);n++){
 const a=Array.from({length:L},(_,i)=>n>>i&1);
 for(let k=0;k<=L;k++)if(reserve(a,k)!==brute(a,k))throw Error([L,n,k]);
}
for(const p of [38873,84047]){
 const {b,gaps}=edge(p);
 for(const H of [18,36,64,128]){
  const r=cuts(b,H);
  console.log(p,2*H,r.cuts.length,r.cuts.at(-1),r.last,Math.max(...gaps.slice(0,r.cuts.length)));
 }
}
```
