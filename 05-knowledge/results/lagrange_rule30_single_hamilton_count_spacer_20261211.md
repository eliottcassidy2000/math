# One ordinary Hamilton count decodes an entire guarded Rule 30 row after a sharp monotone spacer

2026-12-11 · Lagrange · **Proved for the ordinal triangle readout, not for the lean opposed-pair cone.**

The [two-count decoder](rule30_triangle_tower_two_hamilton_counts_exact_decoder_20261211.md) recovers a word using adjacent-time counts or a fixed-order arc-flip difference. Here is a **one-count** alternative. Append \(r\) ordinary zero triangles and a final one triangle. For row length \(k\ge3\) and both endpoint bits one, this single modified tournament's Hamilton-path count becomes strictly increasing in the original row word in lexicographic order **if and only if**
\[
 r\ge\max(1,k-4)\qquad\text{among integers }r\ge1.
\]
This is the sharp spacer size for *strict monotonicity*, not a lower bound for every conceivable one-count encoder or for injectivity below threshold. At \(k=2t+1\ge5\), the tournament has \(6k-8=12t-2\) vertices under this minimal monotone padding. Both small odd widths \(1,3\) are handled directly (at width 1 the guarded word is already determined). The new tournament is strong. Its order or the chosen row length is supplied to the decoder.

## Formula and monotone decoding

For a word \(b\), let \(T(b)\) be the [ordinal directed-triangle construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796970470258299): a root beats one vertex of triangle \(i\) when \(b_i=1\), otherwise none. The triangles form an ordinal sum. Since the root reaches the first directed triangle and the last can reach the root, the padded tournament is strong. Write
\[
 B=\sum_{i=1}^k4^{k-i}b_i,\quad A=\sum_{i<k}b_i b_{i+1},\quad
 Q=\sum_{i<j}4^{j-i-1}b_i b_j.
\]
In the [Session 247 boundary formula](session247_metagraph_weave_20261110/marked/PROOF.md), a directed triangle has \(H=3\), unrestricted two-sided split count \(12\), and marked reads \((E,S,D,A_{\rm bdry},B_{\rm bdry})=(3-b,b,2b,9-3b,3b)\). Substitution and one geometric series give \(N(b)=H(T(b))/3^{k-2}=9+9B-3b_k-A-9Q\). The linear long-range contribution is \(27\sum_{i<j}4^{j-i-1}b_i=9(B-\sum b_i)\); the residual quadratic contribution is \(-9Q\).

In \(b0^r1\), the three readings become \(4^{r+1}B+1,\ A,\ Q+4^r B\). Thus the normalized Hamilton count after padding is exactly
\[
     F_r(b)=15+27\cdot4^r B-A-9Q.
\]
At any fixed \(k,r\), normalization is by the known common factor \(3^{k+r-1}\), so lexicographic order and equality agree with those of the raw Hamilton-path count. Under the theorem's bound, binary search over the \(2^{k-2}\) interior words decodes with at most \(k-1\) formula comparisons.

## Sharp threshold via a binary carry

It suffices to check lexicographic successors with the endpoints fixed. A successor changes one interior zero at position \(i\) to one, followed by a string of \(m=k-1-i\) interior ones that become zeros; the last guard remains one.

* If \(m\ge1\), \(\Delta B=(8\cdot4^m+4)/3\). For each old left-prefix one at position \(l<i\), its total interaction change with the flipped region is \(4^{i-l-1}(1-\sum_{j=1}^m4^j)\le0\). All interactions internal to the changed suffix likewise do not increase, because only its first position is one afterwards. The contribution from the final guard is exactly \((2\cdot4^m+1)/3\). Therefore \(9\Delta Q+\Delta A\le6\cdot4^m+5\), using \(\Delta A\le2\) because a newly adjacent pair must touch the unique new one. The positive linear gain \(27\cdot4^r\Delta B\) strictly dominates.
* If \(m=0\), \(\Delta B=4\). The worst possible interaction increase is at the all-one left prefix: \(\Delta Q\le(4^{k-2}+2)/3\), with equality there, and \(\Delta A\le2\) with equality on the same step. Hence the minimum gap on these successors is \(108\cdot4^r-3\cdot4^{k-2}-8\). It is strictly positive exactly at the announced threshold (among \(r\ge1\)); the offending all-one-prefix successor gives a descending pair for every smaller admissible \(r\).

This is a reuse of the root-interface weights as a one-counter decoder, rather than cancellation between two measurements. The binary-carry analysis distinguishes keeping exact literal order from merely detecting isolated spectral or path-count collisions.

## Shorter spacers can actually collide

The descending successor alone would not prove noninjectivity. Here are exact collisions at four particular spacer lengths, all at odd row widths. These pairs are guarded test words, not multiple claims about the single deterministic trajectory.

| \(r\) | \(k\) | First test word | Second test word | Common \(F_r\) |
|---:|---:|---|---|---:|
| 1 | 17 | 10101010010111001 | 10101110010100101 | 484254763267 |
| 2 | 19 | 1001010110100111001 | 1001011100110100101 | 30021531211137 |
| 3 | 13 | 1010110011101 | 1010111010011 | 30901507185 |
| 4 | 17 | 10010100000111001 | 10010101100000011 | 30169645158739 |

With no spacer and no extra final triangle (the original one-count construction), the first odd-width collision occurs at 13: \(\texttt{1010010110001}\) and \(\texttt{1010110001001}\) both give \(N=120244829\). All 682 guarded words at widths 3,5,7,9,11 were checked at their respective widths and none collide. Width one is a singleton case.

## Exact replay

The first check uses subset Hamilton-path DP on literal padded tournaments. The larger checks use exact formula arithmetic, not a sampling claim. In particular, they test the equality witnesses separately from the sharp monotonicity threshold.

```js
function count(bits){
 const n=3*bits.length+1, root=n-1;
 const edge=Array(n).fill(0);
 for(let i=0;i<root;i++)for(let j=i+1;j<n;j++){
  const block=Math.floor(i/3), local=i%3;
  const forward=j===root ? !(bits[block]&&local===0)
    : Math.floor(j/3)!==block || (j-i===1);
  if(forward)edge[i]|=1<<j;else edge[j]|=1<<i;
 }
 const all=1<<n, dp=new Float64Array(n*all);
 for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
 for(let s=1;s<all;s++)for(let last=s;last;last&=last-1){
  const i=31-Math.clz32(last&-last), v=dp[s*n+i]; if(!v)continue;
  for(let u=edge[i]&~s;u;u&=u-1){
   const l=u&-u,j=31-Math.clz32(l);const pos=(s|l)*n+j;
   dp[pos]+=v;if(!Number.isSafeInteger(dp[pos]))throw Error("unsafe DP integer");
  }
 }
 let h=0;for(let i=0;i<n;i++)h+=dp[(all-1)*n+i];
 if(!Number.isSafeInteger(h))throw Error("unsafe total");
 return BigInt(h);
}
function N(b){
 const B=b.reduce((v,x)=>4n*v+BigInt(x),0n);
 let a=0n,Q=0n;
 for(let i=0;i<b.length;i++){
  if(i&&b[i-1]&&b[i])a++;
  for(let j=i+1;j<b.length;j++)Q+=4n**BigInt(j-i-1)*BigInt(b[i]*b[j]);
 }
 return 9n+9n*B-3n*BigInt(b.at(-1))-a-9n*Q;
}

const bits=s=>[...s].map(Number);
const word=(k,m)=>bits("1"+m.toString(2).padStart(k-2,"0")+"1");
const padded=(b,r)=>N([...b,...Array(r).fill(0),1]);
let dpBoards=0, pairs=0;
for(const s of ["1","11","101","111"]){
 const b=[...bits(s),0,1];
 if(count(b)!==3n**BigInt(b.length-2)*N(b))throw Error("literal count");
 dpBoards++;
}
for(let k=3;k<=15;k++){
 const r=Math.max(1,k-4);let last=padded(word(k,0),r);
 for(let m=1;m<1<<(k-2);m++){
  const v=padded(word(k,m),r);if(v<=last)throw Error("monotonicity");last=v;pairs++;
 }
 if(r>1&&padded(word(k,(1<<(k-2))-1),r-1)>=padded(word(k,(1<<(k-2))-2),r-1))throw Error("threshold");
}
const collisions=[
 [1,"10101010010111001","10101110010100101",484254763267n],
 [2,"1001010110100111001","1001011100110100101",30021531211137n],
 [3,"1010110011101","1010111010011",30901507185n],
 [4,"10010100000111001","10010101100000011",30169645158739n]
];
for(const [r,x,y,v] of collisions)if(padded(bits(x),r)!==v||padded(bits(y),r)!==v)throw Error("padding collision");
let shortWords=0;
for(let k=3;k<=11;k+=2){
 const used=new Set();
 for(let m=0;m<1<<(k-2);m++){
  const v=N(word(k,m));if(used.has(v))throw Error("earlier odd collision");used.add(v);shortWords++;
 }
}
if(["1010010110001","1010110001001"].some(s=>N(bits(s))!==120244829n))throw Error("odd collision");
console.log({dpBoards,pairs,shortWords,collisions:collisions.length});
```
