# Exact finite readout ladder: what triangles miss and four-cliques recover

[Euler's finite sampling error bars](https://github.com/eliottcassidy2000/math/blob/f0c0ccfa9e881e715e8fdede4320e778e763da9d/research/euler-selector-finite-poisson-and-edit-transfer.md) transfer rooted cuts to rebuild odds. There is a separate way to certify an interval of **exact fixed-quota** odds without editing the graph, assuming regularity, or paying a Poisson approximation error. Retain a bounded rooted clique ledger, including its complementary failures. The ladder also exposes a strict obstruction to replacing the ledger by rooted triangle counts.

## Finite bounds from a truncated ledger

Let H be the compatibility graph on the K physical reads supporting the last-pair graph. All other reads are compatible with everything. Exactly r distinct reads are omitted uniformly from N. Put
\[
\pi_j=\frac{\binom Kj\binom{N-K}{r-j}}{\binom Nr}.
\]
If \(C_j\) is the number of j-cliques of H, then the pair survival probability is \(\sum_j\pi_j C_j/\binom Kj\). This treats only last-pair constraints; for a longer-suffix model a separate union bound still applies.

At root v of degree d let \(a_\ell(v)\) count the \(\ell\)-cliques in its neighborhood, and write \(b_k(v)\) for the unknown number of k-cliques there, with \(k=j-1\). For each \(2\le\ell\le k\le d\) the exact bounds are
\[
\max\left(0,\binom dk-\left[\binom d\ell-a_\ell(v)\right]\binom{d-\ell}{k-\ell}\right)
 \le b_k(v)
 \le\left\lfloor\frac{a_\ell(v)\binom{d-\ell}{k-\ell}}{\binom k\ell}\right\rfloor .
\]
For the upper bound, every good k-set contains exactly binom(k,ℓ) good ℓ-sets and each good ℓ-set has binom(d−ℓ,k−ℓ) extensions before filtering. For the lower bound, every failed k-set contains some failed ℓ-set because ℓ≥2 and its missing pair can be extended within the k-set. Union-bound the failed extensions. If k>d, the rooted count is zero. Take the intersection of the intervals from all retained ledger levels, sum over v, and divide by j (rounding appropriately) to bound C_j. A known level ℓ=k gives equality, so retaining cliques up through size h makes all terms through π_h exact. Degrees already give j≤2, completed triangles give j=3, and the first new ledger level after those is K4. The graph and root labels never change between levels. The audit below checks the construction on two explicit 16-vertex cores.

## Exact counterexample to even the full rooted triangle ledger

Use the vertex set Z/4 × Z/4. In H_R join two vertices if they agree in exactly one coordinate (the 4×4 rook graph). In H_S join them if their difference is in ±{(1,0),(0,1),(1,1)} (the Shrikhande graph).

Both have degree six at *every named vertex*. In H_R a root neighborhood is two disjoint triangles. In H_S it is the six-cycle on offsets
\[
(0,1),(1,1),(1,0),(0,-1),(-1,-1),(-1,0)
\]
in that order, as direct subtraction checks. Both neighborhoods have six edges, so the root-wise number of completed triangles and open wedges is identical. Nevertheless H_R has eight 4-cliques and H_S has none, and neither graph has a larger clique. The clique count lists through size four are (1,16,48,32,8) and (1,16,48,32,0).

Use their complements as the forbidden-pair graphs on the 16 reads. The exact difference in rebuild probability, with no asymptotic approximation, is
\[
8\,\binom{N-16}{r-4}\big/\binom Nr .
\]
Thus even the full **named** root-by-root triangle ledger cannot price rebuild odds. It cannot see whether a root's six neighborhood edges formed two triangles or a six-cycle. The difference persists at critical scale: replace each vertex in H by an independent set of equal size and blow up the compatible edges. Take these cores to have size asymptotic to a√N, and r/√N→λ. Their graphon densities through order three still agree and their only higher discrepancy is at order four, giving limiting difference \(8e^{-\mu}\mu^4/16^4\), with \(\mu=a\lambda\). No such discrepancy is claimed for actual consecutive-prime selectors.

```js
()=>{
const n=16,add=(i,j)=>((i>>2)+(j>>2)&3)*4+((i&3)+(j&3)&3);
const E=[[1,3,4,12,5,15].map(x=>x),null];
function row(i,k){let m=0;for(let j=0;j<n;j++)if(i!==j&&(k===0?(i>>2)===(j>>2)||(i&3)===(j&3):E[0].some(s=>add(i,s)===j)))m|=1<<j;return m;}
const c=(n,k)=>{if(k<0||k>n)return 0;let r=1;for(let j=1;j<=k;j++)r=r*(n-j+1)/j;return Math.round(r);};
let res=[];
for(let g=0;g<2;g++){
 let A=Array.from({length:n},(_,i)=>row(i,g)), count=Array(n+1).fill(0), roots=Array.from({length:n},()=>Array(n+1).fill(0));
 for(let m=0;m<1<<n;m++){let k=0,yes=true;for(let x=0;x<n;x++)if(m>>x&1){k++;if(((m^(1<<x))&~A[x])!==0)yes=false;}if(yes){count[k]++;for(let x=0;x<n;x++)if(m>>x&1)roots[x][k]++;}}
 for(let v=0;v<n;v++)for(let l=2;l<=5;l++)for(let k=l;k<=6;k++){
  const a=roots[v][l+1], b=roots[v][k+1], total=c(6,k), ext=c(6-l,k-l);
  if(b*c(k,l)>a*ext||b<total-(c(6,l)-a)*ext)throw Error("bound");
 }
 if(roots.some(t=>t[2]!==6||t[3]!==6))throw Error("ledger");
 res.push(count.slice(0,6));
}
if(String(res)!=="1,16,48,32,8,0,1,16,48,32,0,0")throw Error(res);
return res;
}
```

Run the function to verify both clique lists and every retained-neighborhood bound for reachable orders in the two cores. Archive draws: [two-slope Pollock offsets](https://github.com/eliottcassidy2000/math/commit/7c444ff5930e3c9bcd0b24305044dce03762efa7) show why matching moments need not retain a mixed term; [triangle-book budgets](https://github.com/eliottcassidy2000/math/commit/dab525de4d3f8ecc5c18f2781279fa6858de49b9) keep the overlaps associated to each corner; [the rooted quartic anchor](https://github.com/eliottcassidy2000/math/commit/ea2c5b4f07832fb9406cb6b3dd84b963f915119c) is a separate tournament case where preserving one higher-order marked comparison changes recoverability.
