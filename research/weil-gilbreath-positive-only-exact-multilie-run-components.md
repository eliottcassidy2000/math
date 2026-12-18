# Positive-only shifted Gilbreath reports: exact damage from any lie budget

The [disagreement-position certificate](https://github.com/eliottcassidy2000/math/blob/4dbc7d1db0c378fdc8bc009c00bc62ea750c8d29/research/cauchy-gilbreath-shifted-short-tape-reserve-ladder.md) ignores agreements. Its matching proof loses at most one certified odd per wrong report; here is the exact robust reserve, which can be larger. Unlike the [full signed dynamic program](https://github.com/eliottcassidy2000/math/blob/d3934b8b916b6ccce3a2b700aa99093830dbe74d/research/gilbreath-shifted-odd-reserve-multiple-wrong-comparisons.md), this requires only a positive-report list. A comparison is between adjacent cells of one lane; a positive report says the endpoints differ. An omitted report imposes no constraint. Up to e listed reports may be wrong.

Form maximal paths of reported edges, with vertex counts n_i≥2. Write K=Σ floor(n_i/2) and B=#{i:n_i is even}. The exact minimum number of odd cells compatible with the reports is

    K − min(K, e, floor((e+B)/2)).

Equivalently, losing r of the clean reserve costs exactly 2r−min(r,B) lies, for 0≤r≤K. In particular, when every positive run has an even number of edges, a single wrong report cannot lower the certificate at all. The relevant parity is the run length, not the parity of the total number of positives.

## Proof

Treat false positive edges as deletions. Once deleted, assign alternate colors to each surviving connected path with its smaller color class odd. Isolated cells can be even. This constructs a completion with at most the specified number of errors; conversely any completion deletes its false reported edges and must retain at least each survivor's minority count. Thus the optimum reduces exactly to a cut budget.

A path on n vertices has reserve floor(n/2). Cut it into components of sizes n_j, counting isolated vertices. The decrease is (#{j:n_j odd}−(n mod 2))/2. After t cuts there are t+1 pieces, so reducing by r>0 needs at least 2r−1 cuts when n is even and 2r cuts when n is odd. The bounds are attained by isolating that many consecutive end vertices: the remaining path then has odd length in vertices and at least one vertex. Thus an even-vertex path offers a one-cut discount on its first lost odd; every further lost odd costs two cuts, and odd-vertex paths offer no discount. Take the discount in as many paths as possible before using undiscounted units. The capacities sum to K, giving the formula.

## Consecutive-prime replay through 30 million

Use the same shifted tape with sixteen erased phases as the cited disagreement-position work. Entries below are sharp for the positive-only certificate. Each nontrivial preceding width has an actual prime-tape witness, reported in the replay output. The high-reserve integer criterion is a different problem.

| Wrong positive reports allowed | Reserve 1 | 2 | 4 | 8 | 16 | 24 | Reserve at width 144 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 41 | 43 | 51 | 72 | 106 | 126 | 27 |
| 1 | 43 | 48 | 57 | 74 | 108 | 132 | 26 |
| 2 | 45 | 51 | 59 | 76 | 111 | 136 | 25 |
| 3 | 51 | 54 | 63 | 82 | 114 | 139 | 24 |
| 4 | 52 | 57 | 72 | 86 | 116 | not reached | 23 |

For example width 132 is sharp for 24 guaranteed odds with one wrong positive report; at width 131 the first failing prime is 3,731,759. For three wrong positive reports the sharp width for the same target is 139. These are finite statements on actual primes, not uniform run estimates.

The [marked matrix-halves chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) suggests retaining the comparison addresses. The [Pell retreat front](https://github.com/eliottcassidy2000/abstract-structures/blob/c3b301dee872e8caadca840b607b26629015e4ed/abstract-concepts/pell-octant-retreat-front-rule90-collatz-clock.md) gives an independent exact XOR control tape. The [integer-driver alias](https://github.com/eliottcassidy2000/abstract-structures/blob/cc6f2e6e381268feefb7aaab8b2fd1537739eb77/abstract-concepts/gilbreath-depth118-sharp-short-append-reduction-and-parity-alias.md) marks the limit: even a perfect positive-only certificate does not recover absolute driver heights.

```js
const report=console.log;
const X=30000000,L=16,Q=144,E=4,c=new Uint8Array(X+1),p=[];
for(let n=3;n<=X;n+=2)if(!c[n]){
  p.push(n);if(n*n<=X)for(let j=n*n;j<=X;j+=2*n)c[j]=1;
}
const w=Uint8Array.from(p,n=>(n>>1)&1);
for(let t=1;t<w.length;t*=2)for(let i=0;i<w.length;i++)if(i&t)w[i]^=w[i^t];
const h=new Uint8Array(Q-L),run=new Uint8Array(L),
      A=Array.from({length:E+1},()=>new Uint16Array(Q+1).fill(10000)),
      W=Array.from({length:E+1},()=>new Uint32Array(Q+1));
for(let m=L;m<w.length;m++){
  let x=w[m-L];
  for(let i=0;i<h.length;i++){let y=h[i];h[i]=x;x^=y;}
  run.fill(0);let k=0,b=0;
  for(let i=0;i<h.length&&i+L+1<=m;i++){
    const j=i&(L-1),q=i+L+1,old=run[j];
    if(h[i]){if(old&1)b--;else{k++;b++;}run[j]++;}
    else run[j]=0;
    for(let e=0;e<=E;e++){
      const r=k-Math.min(k,e,(e+b)>>1);
      if(r<A[e][q]){A[e][q]=r;W[e][q]=p[m];}
    }
  }
}
if(p.length!==1857858)throw Error("wrong tape");
for(let e=0;e<=E;e++){
 const out=[1,2,4,8,16,24].map(k=>{let q=A[e].findIndex((v,i)=>i>L&&v>=k);return [k,q,W[e][q-1]]});
 report({e,out,last:A[e][144]});
}
```
