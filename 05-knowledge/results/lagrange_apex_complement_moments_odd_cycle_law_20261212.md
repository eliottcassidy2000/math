# Sharp complementary mask budgets to the eighth Hamilton moment

2026-12-12. Extend [Heraclitus's six-mask mean/variance result](heraclitus_apex_weighted_complement_variance_exact_six_20261212.md). Fix a single named tournament and let H(x) count Hamilton paths after attaching a named apex by mask x. Within a complementary pair x, −x, the two masks have equal positive weights; different pairs can have different weights. The fair target is the law under the uniform bank.

**For each d=3,…,8, the worst-case budget for preserving the first d raw moments is exactly 2(d+1) masks.** The transitive four-vertex wing witnesses d=3; the same transitive five-vertex wing witnesses each d=4,…,8. This is not a bank universal over labeled cores.

## The affine bound and its witnesses

For pair outcomes a,b, use the column v_d(a,b)=(2,a+b,…,a^d+b^d). The target is the average over the original equal-weight pairs. All columns have first coordinate 2, so the affine dimension is at most d. Any positive representation with more than d+1 columns has an affine dependence; move along it until a weight reaches zero. Repeat. Rational weights suffice.

The distinct profiles and their multiplicities, computed by exact Hamilton-path subset DP written below, are:

- Order 4: (1,1):1, (1,9):2, (3,5):2, (1,11):1, (3,9):1, (5,5):1.
- Order 5: (1,1):1, (1,17):2, (3,9):2, (1,23):2, (5,5):1, (3,19):2, (5,11):2, (5,15):2, (9,9):2.

The DP initializes every one-vertex path and extends an existing path to each unused outneighbor. It counts each Hamilton path once by its prefix chain. For each d, let T be the sum of all columns with their original multiplicities (normalization does not affect span). For every d-element subset of the distinct columns, the replay verifies that adding T increases the exact rank. Thus no d columns can attain the fair target, even with signed weights. Testing subsets of size d covers smaller subsets by extension. The respective numbers of subsets are 20, 126, 126, 84, 36, 9.

## The full law has a graph, and odd cycles matter

Make a graph with one vertex per possible Hamilton count. Each distinct pair profile is an undirected edge between its two outcomes, with a loop if they agree. Give an edge the probability of using its pair. Twice the desired outcome law is exactly the unsigned incidence matrix applied to these probabilities; loops have column 2e_v. Preserving the full law is therefore a nonnegative edge-weight problem with prescribed vertex sums, *not* a cyclic-cut or mean-only test.

The columns on a set of edges are independent exactly when every component is a tree or has one cycle and that cycle is odd (including a loop). Delete leaves: a leaf equation fixes its unique edge. For a remaining simple cycle, the homogeneous differences alternate, hence close nontrivially exactly at even length. A loop alone has column 2e_v. With two or more independent cycles the edge count exceeds the vertex count, forcing dependence. Thus a smallest weighted support for any feasible target can always be taken to have only trees and odd-unicyclic components: if it has a dependence, use its null vector to eliminate an edge without changing any vertex sum. The sum of column entries is 2, so that vector has both signs. Integral vertex totals on an independent support force integer weights on the trees and at most halves on the odd cycles, by leaf-stripping and the final alternating equations.

For the five-vertex transitive wing the whole graph consists of three trees with a loop attached to each: {1,17,23} loop at 1, {3,9,19} loop at 9, and {5,11,15} loop at 5. Hence the full-law weights on all nine profiles are uniquely forced, all positive, and exactly **18 masks** are necessary and sufficient. There are nine outcome values, so normalization and moments 1 through 8 recover the full law by Vandermonde inversion. The criterion applies to any fixed wing; it does not say that degree 8 suffices for arbitrary wings.

## Archive connections

- [Hoffman–Singleton barbell label charts](../../research/hoffman-singleton-triangle-normality-barbell-labels.md): both problems use leaf removal and alternating equations, but the old chart has additional label constraints on a bipartite switch graph. Its two-circle integrality result does not transfer to unsigned complement-pair columns. A lone odd cycle, harmless for independence here, can introduce a denominator 2.
- The exact count 126 of subset checks at d=4 and d=5 also occurs as a [Fibonacci/Pascal strand entry](pascal_fibonacci_alignment.out), and as an archived [observer-map degree](../../01-canon/theorems/THM-4258-w0-three-sample-attachment-recurrence-and-two-torsion-sidecar.md). These are separate uses, not moment identities.
- Fermat's 15,868 exact checks of the [two-report Zeckendorf wrap](fermat_zeckendorf_twisted_wrap_two_report_reconstruction_20261212.md) match the count of surviving components in the [June Lonely Runner core audit](../../poke-forum/posts/20260629-lrc14-minimal-bad-core-cover-extractor/post.md). The shared question is what a compressed report still recovers; no identification of the counted objects is implied.

## Exact replay

```js
function counts(n,t){
 const N=1<<n, k=n+1, E=1<<k, A=Array.from({length:n},()=>Array(n).fill(false));let p=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=!!(t>>p++&1);A[j][i]=!A[i][j];}
 const H=[];
 for(let m=0;m<N;m++){
 const dp=new Int32Array(E*k);
 const edge=(i,j)=>i===n?!(m>>j&1):j===n?!!(m>>i&1):A[i][j];
 for(let i=0;i<k;i++)dp[(1<<i)*k+i]=1;
 for(let s=1;s<E;s++)for(let i=0;i<k;i++)if(dp[s*k+i])for(let j=0;j<k;j++)if(!(s>>j&1)&&edge(i,j))dp[(s|1<<j)*k+j]+=dp[s*k+i];
 H.push(dp.slice((E-1)*k).reduce((a,b)=>a+b,0));}
 return Array.from(new Map(H.slice(0,N/2).map((a,i)=>[i, [Math.min(a,H[N-1-i]),Math.max(a,H[N-1-i])]])).values());
}
function rank(a){
 a=a.map(r=>r.map(BigInt)); let rank=0;
 for(let i=0;i<(a[0]?.length??0)&&rank<a.length;i++){
 let j=a.findIndex((r,j)=>j>=rank&&r[i]!==0n);if(j<0)continue;
 [a[j],a[rank]]=[a[rank],a[j]];const pivot=a[rank][i];
 for(j=rank+1;j<a.length;j++)if(a[j][i]!==0n){const f=a[j][i];for(let l=i;l<a[j].length;l++)a[j][l]=pivot*a[j][l]-f*a[rank][l];}
 rank++;}
 return rank;
}
function witness(P,d){
 const V=P.map(([a,b])=>Array.from({length:d+1},(_,k)=>BigInt(a)**BigInt(k)+BigInt(b)**BigInt(k)));
 const U=Array.from(new Map(V.map(r=>[r.join(),r])).values());
 const T=V[0].map((_,j)=>V.reduce((s,r)=>s+r[j],0n));
 let checked=0;
 function search(B,i){
 if(B.length===d){checked++;return rank([...B,T])>rank(B);}
 for(let j=i;j<=U.length-d+B.length;j++)if(!search([...B,U[j]],j+1))return false; return true;}
 return U.length>=d&&search([],0)?{checked,distinct:U.length,target:T.map(String),P}:null;
}
for(let d=3;d<=8;d++){
 const n=d===3?4:5,r=witness(counts(n,0),d);
 if(!r)throw Error('missing witness '+d);
 console.log(d,n,r.checked);
}
```
