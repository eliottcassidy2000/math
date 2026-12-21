# Overlapping anchors shrink the many-erasure tournament threshold

For t≥2, suppose h≥2t+1, and put m=binom(h,2), b=binom(h−1,2). At a prime p with p>4t²−2t, the optimal generator rank b−t survives any t erased matchings in the packed, degree-decoded tournament model iff p+1≥m. In particular the exact threshold holds at every h with binom(h,2)−1>4t²−2t. This replaces the sufficient layer bound 4t−1 of [Cauchy](https://github.com/eliottcassidy2000/math/blob/a00e72e3ed643719b966934444d0a3f389c12ac0/research/cauchy-recaman-many-erasure-optimal-prime-threshold.md) by about 2√2·t. The sufficient condition is on the actual prime, so it can also hold when the arithmetic lower endpoint misses it but the first prime clears it.

The cycle-correction reduction is Cauchy's: one needs a t-dimensional space of circulations in the complete layer graph, whose projection on any t marked edges is invertible. Its column vectors form an arc. A plane projection through t−2 chosen columns yields p≥m−t+1≥t, and [Ball's theorem](https://ems.press/journals/jems/articles/4400) then gives m≤p+1. The constructions below use explicit Vandermonde directions, which are a purely combinatorial finite graph readout.

## One bank with many strongly overlapping anchors

Use one core K_(2t+1). For each core vertex v, the core minus v is a K_(2t) anchor and has the square rooted divergence determinant from Cauchy's proof, in the directions (1,x,...,x^(t−1)). Each determinant is nonzero as a polynomial: decompose K_(2t) into t spanning trees and give each tree a constant distinct evaluation label; in the dual, those t evaluations force a constant potential. This specialization is only a nonvanishing test, not the final assignment.

Multiply all 2t+1 determinants and the Vandermonde on all m0=t(2t+1) core edge labels. Every specific edge lies in exactly 2t−1 anchors. Thus the product is nonzero and its degree in each *individual* variable is at most

    (2t−1)(t−1)+(m0−1)=4t²−2t.

Since this is less than p, grid interpolation gives distinct finite labels on the whole core making every anchor rigid. The remaining whole-graph edges get unused projective-line labels, with infinity allowed if m=p+1.

No matter which one column is discarded, an intact anchor exists: for an internal deletion omit one endpoint, and for an external deletion use any anchor. The dual potentials are constant there. Every outside vertex has at least 2t−1 surviving edges to that anchor. Their distinct directions, any t independent, force the same constant on every outside vertex. Thus deleting any one column leaves rank t(h−1). This use of a *single* deleted column is to ensure a nonvanishing coordinate functional on the weight kernel, not to simulate the t matching losses.

As in Cauchy, the weight kernel has dimension m−t(h−1) and each of its m coordinate hyperplanes is proper. This dimension exceeds two in the stated prime regime when m=p+1; if m≤p at most p proper hyperplanes never cover anyway. Indeed when h=2t+1 the dimension is t; the only possible dimension-two case is t=2,h=5, where m=10<p. A cover by p+1 hyperplanes must be a pencil with codimension-two common intersection; these coordinate hyperplanes intersect in zero. Hence there exist simultaneous nonzero weights. The weighted moment directions furnish the required circulations. The layer decoder and matching reinterpretation are as in Cauchy's proof.

The first newly covered thresholds include (t,h,p)=(3,9,37),(4,12,67),(5,14,97),(6,17,137). Below this new layer range there is no impossibility claim. As in the Recamán gate, exact readout is not an intrinsic ordinary-Aut reset.

## Integer-only witness replay

For the four triples, the following standalone JavaScript constructs a full-support balance over the named prime. All t-minors are then nonzero by distinctness of x. The exact runs returned weight assignments on attempts 3, 1, 1 and 1, respectively.

```js
function trial(t,h,p) {
 let s=1; const rnd=n=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s%n};
 const mod=a=>((a%p)+p)%p, inv=a=>{for(let b=1;b<p;b++)if(a*b%p===1)return b;throw Error("inverse")};
 const E=[];for(let i=0;i<h;i++)for(let j=i+1;j<h;j++)E.push([i,j]);
 const m=E.length,n=t*(h-1), x=E.map((_,i)=>i);
 for(let i=m-1;i;i--){const j=rnd(i+1);[x[i],x[j]]=[x[j],x[i]]}
 const X=Array.from({length:n},()=>Array(m).fill(0));
 E.forEach(([i,j],e)=>{let u=1;for(let k=0;k<t;k++,u=u*x[e]%p){if(i)X[(i-1)*t+k][e]=u;if(j)X[(j-1)*t+k][e]=mod(-u)}});
 const A=X.map(r=>[...r]);let r=0;const pivot=[];
 for(let c=0;c<m&&r<n;c++){let q=r;while(q<n&&!A[q][c])q++;if(q===n)continue;
 [A[r],A[q]]=[A[q],A[r]];let v=inv(A[r][c]);for(let k=c;k<m;k++)A[r][k]=mod(A[r][k]*v);
 for(let l=0;l<n;l++)if(l!==r&&A[l][c]){const u=A[l][c];for(let k=c;k<m;k++)A[l][k]=mod(A[l][k]-u*A[r][k])}
 pivot.push(c);r++}
 if(r!==n)throw Error("rank");const free=x.map((_,i)=>i).filter(i=>!pivot.includes(i));
 for(let attempt=1;attempt<10000;attempt++){const w=Array(m).fill(0);for(const j of free)w[j]=1+rnd(p-1);
 pivot.forEach((c,i)=>{w[c]=mod(-free.reduce((s,j)=>s+A[i][j]*w[j],0))});
 if(w.every(Boolean)&&X.every(row=>mod(row.reduce((s,a,j)=>s+a*w[j],0))===0))return {t,h,p,x,w,attempt};}
 throw Error("no full support");
}
for(const a of [[3,9,37],[4,12,67],[5,14,97],[6,17,137]])console.log(trial(...a));
```

## Concurrent improvement

[Riemann's redundant spanning-tree anchor](https://github.com/eliottcassidy2000/math/blob/1ed356da3593b2785343940ab23da4b8ffe1a51d/research/riemann-recaman-many-erasure-single-robust-anchor.md) gives a sharper asymptotic layer bound, 2t+2√t+O(1). The vertex-deletion proof above is a different certificate using a smaller core K_(2t+1), at the cost of larger individual polynomial degree; the four replays remain explicit examples. The 9-, 12-, and 14-layer thresholds were found independently by that method as well.
