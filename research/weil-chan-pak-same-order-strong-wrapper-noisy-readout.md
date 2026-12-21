# Same-order strong tournament probes read the host count despite bad reports

[Shannon's two-vertex strong wrapper](https://github.com/eliottcassidy2000/math/blob/cca3db479645aa5b29c69e7dc47e2cbc78c03f01/research/shannon-chan-pak-strong-border-one-eighth-communication-wedge.md) preserves a second binary digit of the Hamilton-path count. Keeping two named path-cover quantities, rather than the wrapped count alone, gives an exact recovery construction. With four probes on strong tournaments of the **same order m+5**, one arbitrary bad report is correctable, either for the full count or its residue modulo any power of two.

## Two slots, including the overlooked double split

For an m-vertex nonempty host T write H for its Hamilton-path count and P for its number of ordered covers by two paths, including empty slots. An ordinal tail of k vertices leaves H unchanged and multiplies P by 2^k: each tail vertex chooses a slot, and its position within that slot is forced. Fix R and let 0<=k<R. Put the padded host, a singleton, and a transitive tournament of size R-k around a directed triangle in that order. All resulting tournaments are strong and have order m+R+1.

For arbitrary tournaments A,V with a singleton between them in the cyclic order, let H_A,H_V be their path counts and let Q_A,Q_V count two-slot covers with both slots nonempty. A path contributes according to the run pattern: three rotations with neither module split, one run pattern for each single split, and one for the double split (V₁,A₁,singleton,V₂,A₂). Hence the count is 3H_AH_V+Q_AH_V+H_AQ_V+Q_AQ_V. Substituting the empty-slot terms gives, for the probe above,

    W_k = a_k H + b_k P,
    a_k = 3−2^(R−k),   b_k = 2^R−2^k.

For R=2 the two readings are -H+3P and H+2P, and 3 times the second minus 2 times the first equals 5H. For R=3 all three readings give integral identities without any division:

    H = −2W₀+5W₁−4W₂,       P = 3W₀−8W₁+7W₂.

## Exact and modular correction from a bank

For k<j, b_k has binary valuation k, b_j has valuation j, and both a's are odd. Consequently the coefficient of H in

    (b_j/2^k) W_k − (b_k/2^k) W_j

is odd, while P cancels. Any two readings recover H over the integers, and any two recover H modulo 2^s without loss, since an odd coefficient is invertible there. For integer reads the same nonzero determinant also gives P. For residues, P need not be determined at full precision; this does not impair H.

Thus any two valid response words with distinct target H agree at at most one position. Ordinary unique decoding corrects t arbitrary reports and e further erased reports whenever R>=2t+e+2. A direct decoder tries pairs, computes candidate H, and keeps one with the required agreement (over a finite ring, solve the remaining linear congruences for P or enumerate P). The statements concern errors in individual reported counts, not the relative-rank error in the Tate exchange manuscript.

## Native 2-adic cutoff and sharpness

[Grinberg–Stanley's odd-cycle expansion, Theorem 1.39](https://arxiv.org/pdf/2307.05569#page=14) evaluated at two variables equal to one counts P. A directed odd cycle cover with f fixed vertices and c nontrivial cycles contributes 2^(f+2c); the two colors assign its cycles to slots. For odd m>=3 this shows P≡4 times the parity of spanning directed cycles (mod 8). For even m>=4 it shows P≡8 times the parity of directed (m−1)-cycles (mod 16). The respective universal divisibilities 4 and 8 are sharp: take the transitive order with only the first/last arc reversed at odd size (its spanning directed cycle is unique), and for even size append one ordinal singleton. Thus the bare two-vertex wrapper has an exact odd/even universal cutoff, and each appended ordinal vertex buys one further universal bit in that wrapper. At m=2 the bare cover count is 4.

This mirrors the automorphism-tower theme of retaining a named hidden quantity while moving the surrounding blocks: the order is unchanged across probes, but the two coefficients are not. An integer linear combination of probe counts is **not** a single tournament count. It yields no claim of exact prime coverage for Chan–Pak. The [zero-transcript atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/faf1b1617a28be50b6a306f503b878e288c6ca2f/abstract-concepts/zero-transcript-rank-budget-for-split-counts.md) and the [earlier sparse border observer](https://github.com/eliottcassidy2000/math/blob/be150368e0d4028795da5f91d75ca4baca9221b8/research/shannon-tate-inspired-tournament-marked-border-communication-lower-bound.md) give separate bit and query notions that should not be substituted for this error model.

```js
function counts(N,e){
 const d=Array.from({length:1<<N},()=>Array(N).fill(0));
 for(let i=0;i<N;i++)d[1<<i][i]=1;
 for(let s=1;s<1<<N;s++)for(let i=0;i<N;i++)if(d[s][i])for(let j=0;j<N;j++)if(!(s>>j&1)&&e(i,j))d[s|1<<j][j]+=d[s][i];
 const h=d.map(row=>row.reduce((a,b)=>a+b,0));h[0]=1;
 return [h.at(-1),h.reduce((s,x,i)=>s+x*h[(1<<N)-1-i],0)];
}
function old(N,w){const x=Array.from({length:N},()=>Array(N).fill(false));let k=0;for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){x[i][j]=!!(w>>k++&1);x[j][i]=!x[i][j];}return (i,j)=>x[i][j];}
function newEdge(n,host,k){
 const block=i=>i<n+k?0:i===n+k?1:2;
 return (i,j)=>{const a=block(i),b=block(j);if(a!==b)return (a+1)%3===b;if(i<n&&j<n)return host(i,j);return i<j;};
}
let matches=0;
for(let n=1;n<=4;n++)for(let w=0;w<1<<(n*(n-1)/2);w++){
 const e=old(n,w),[H,P]=counts(n,e);
 for(let R=2;R<=4;R++){
 const W=Array.from({length:R},(_,k)=>counts(n+R+1,newEdge(n,e,k))[0]);
 for(let k=0;k<R;k++){if(W[k]!== (3-(1<<(R-k)))*H+((1<<R)-(1<<k))*P)throw Error("wrapper");matches++;}
 if(R===3&&(-2*W[0]+5*W[1]-4*W[2]!==H||3*W[0]-8*W[1]+7*W[2]!==P))throw Error("integral inverse");
 }
}
if(matches!==675)throw Error("coverage "+matches);
```
