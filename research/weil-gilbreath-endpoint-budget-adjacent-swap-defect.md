# A sharp adjacent-swap defect for the matched endpoint rank bound

The [sharp endpoint budget](https://github.com/eliottcassidy2000/math/blob/feaf3a4592d12ed44967097538009fc7bd07596c/research/gilbreath-prime2-sharp-endpoint-budget-at-fixed-binary-rank.md) counts the nonzeros required to hide support matching rank. [Ramanujan's equality classification](https://github.com/eliottcassidy2000/math/blob/149e8f7527880a1c12746d170ec135a5e26474e4/research/ramanujan-gilbreath-pascal-cover-sharp-sparsity-budget.md) forces balanced rank-one square blocks at equality. Here is a quantitative increment for marked support that is not a union of squares. It applies over every field.

Take an m-by-m matched submatrix, and label the matched row and column of each pair by the same index. Let S_i be the support of row i, w_i=|S_i|, and r the rank of the full matrix. In particular i∈S_i. Write
```
V = sum_i 1/w_i.
```
For a pair i,j, put eta_ij=0 when neither off-diagonal entry is present. For a one-way arc i→j use eta_ij=1/(w_i−1). If both arcs are present, set
```
eta_ij = 1/(w_i−1) + 1/(w_j−1) − 2/(|S_i ∪ S_j|−1).
```
Then, sharply,
```
r − V ≥ (1/(2m)) sum_{i<j} eta_ij.                         (1)
```
Both V and all the defects depend on the chosen matching; retain that mark. One may maximize the resulting bound over matchings. In a fixed-origin coordinate Pascal chart, the entries are distinct endpoints; do not apply this to physical routes without the hypotheses that give a coordinate chart.

## Adjacent pairs and a deterministic triangular minor

For a permutation of the matched indices let X count rows i whose own index is first in S_i. The selected rows and columns form a triangular minor, hence X≤r and E X=V. Swap adjacent indices i,j. Other rows see the same earlier-index sets. With one arc i→j, X changes precisely if every index in S_i outside i,j is later than the pair. Condition on i,j being adjacent, and contract them into one item in the uniform permutation: this event has probability 1/(w_i−1). With both arcs, each index would win only if unblocked by earlier outsiders; the swap changes X iff exactly one is unblocked. Inclusion–exclusion gives the displayed eta. Thus the expected total number of adjacent swaps that would change X is 2 sum eta_ij /m, since a given pair is adjacent with probability 2/m.

For a fixed partition into disjoint adjacent position pairs, condition on the unordered indices of each paired slot and all unpaired slots. Orientations are independent fair coins. For each pair, the *total* of its two row contributions depends only on its own orientation, because the set in earlier slots is fixed. An active pair changes that total by one. One may orient all active pairs for their larger total at once; the resulting X cannot exceed r. Therefore the expected deficit r−V is at least half the expected number of active pairs in the chosen partition. Apply this to both alternating partitions of the adjacent position edges and average; in total each position edge occurs once. This proves (1). No independence of overlapping pairs is used.

Sharp test over every field: the rows (1,1,1), (1,1,0), (0,0,1) have rank 2, V=11/6 and sum eta=1; equality holds in (1). If r=V, all eta vanish, so there are no one-way arcs and adjacent rows have identical support. This recovers the union-of-squares structure underlying the separate sharp equality classification.

## Consequences for endpoint budgets and bounded support

For N total nonzeros and q=floor(m/r) (with 1≤r≤m), put N_0=(2q+1)m−q(q+1)r. The following is an identity:
```
N−N_0 = (N−sum_i w_i) + q(q+1)(r−V) + sum_i (w_i−q)(w_i−q−1)/w_i.
```
All terms on the right are nonnegative. In particular the occurrence of marked asymmetry or an induced three-path has a surcharge of at least q(q+1) sum eta/(2m), *in addition* to exterior nonzeros and row-size imbalance. In the integer calculation one can round the total lower bound up.

For maximum row size D≥2, L one-way support pairs alone imply r−V≥L/[2m(D−1)]. If the support is symmetric, let T be the number of induced three-vertex paths after dropping the diagonal loops. On a bidirectional edge, put X_i=S_i minus the paired indices, and X_j likewise. It contributes at least |X_i symmetric-difference X_j|/[(D−1)(2D−3)] to eta: subtract each union reciprocal separately. Every induced three-path is counted at each of its two edges. Thus r−V≥T/[m(D−1)(2D−3)]. These are one-way certificates, not statements locating or realizing such defects on the prime-2 collar. Separately, the [Granville named-cube bound](https://github.com/eliottcassidy2000/math/blob/b871d5132c39f7f62d26f7ca2d575494a5d2a64e/research/gilbreath-granville-named-cubes-and-local-sparse-word-normality.md) is in a random model; it supplies neither the support pattern nor a uniform estimate for consecutive primes.

Source mechanisms from outside the carrier: [swap partners before reading in Erdős #600](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/joint-switch-legality/README.md) motivates keeping the original pairing; the [mixed-direction atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) motivates testing one-way versus common-neighbor defects separately; [adaptive pivot charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md) motivates charging a full minor instead of counting every surviving support edge.

## Exhaustive replay (JavaScript)

All 4,165 binary diagonal-one supports through size four, every ordering and adjacent swap, and the original extremal blocks.

```js
function perms(n){
 const r=[];
 function f(a,S){if(a.length===n){r.push(a);return;}for(let i=0;i<n;i++)if(!(S>>i&1))f([...a,i],S|(1<<i));}f([],0);return r;
}
function rank(A){
 const a=A.slice();let r=0;for(let j=0;j<a.length;j++){
 let i=r;while(i<a.length&&!(a[i]>>j&1))i++;if(i===a.length)continue;
 [a[r],a[i]]=[a[i],a[r]];
 for(i=r+1;i<a.length;i++)if(a[i]>>j&1)a[i]^=a[r];
 r++;
 }return r;
}
function pc(x){let n=0;while(x){x&=x-1;n++;}return n;}
function score(A,p){let S=0,x=0;for(const i of p){if(!(A[i]&S))x++;S|=1<<i;}return x;}
function eta(A,i,j){
 const a=A[i],b=A[j],x=a>>j&1,y=b>>i&1;
 if(!x&&!y)return 0;
 if(x&&!y)return 1/(pc(a)-1);
 if(y&&!x)return 1/(pc(b)-1);
 return 1/(pc(a)-1)+1/(pc(b)-1)-2/(pc(a|b)-1);
}
function verify(){
 let count=0,extreme=[],maxratio=0;
 for(let n=1;n<=4;n++){
 const ps=perms(n),m=n*(n-1);let eq=0;
 for(let z=0;z<1<<m;z++){
  const A=Array.from({length:n},(_,i)=>1<<i);let k=0;
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j)A[i]|=(z>>k++&1)<<j;
  const r=rank(A),q=Math.floor(n/r),s=n%r,E=(r-s)*q*q+s*(q+1)*(q+1);
  const W=A.map(pc),v=W.reduce((a,w)=>a+1/w,0);
  let R=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)R+=eta(A,i,j);
  let brute=0,avg=0;
  for(const p of ps){const i=score(A,p);avg+=i;for(let j=0;j<n-1;j++){
    const a=p.slice();[a[j],a[j+1]]=[a[j+1],a[j]];if(score(A,a)!==i)brute++;
  }}
  if(Math.abs(brute/ps.length-2*R/n)>1e-9||Math.abs(avg/ps.length-v)>1e-9||R>2*n*(r-v)+1e-9)throw Error([n,z]);
  if(r>v+1e-9)maxratio=Math.max(maxratio,R/(n*(r-v)));
  if(W.reduce((a,b)=>a+b,0)===E){
   if(R>1e-9)throw Error([n,z,"equality"]);
   for(let i=0;i<n;i++)for(let j=0;j<n;j++)if((A[i]>>j&1)&&A[i]!==A[j]) throw Error([n,z,"blocks"]);
   eq++;
  }count++;
 }
 extreme.push(eq);
 }return [count,extreme,maxratio];
}
const got=verify();
if(JSON.stringify(got)!=="[4165,[1,2,5,11],2]")throw Error(JSON.stringify(got));
console.log(got);
```
