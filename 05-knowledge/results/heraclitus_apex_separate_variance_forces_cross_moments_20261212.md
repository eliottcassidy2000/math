# Separate apex variances force the full cross-moment law on the Fibonacci wings

Dec. 12, 2026. Extends [Lagrange's joint second-moment bank](lagrange_apex_cross_moment_mask_banks_20261212.md). The same bank need only match the fair mean and variance for each *individual* transitive core in every labeling, plus the variance on **one fixed core obtained by flipping one edge**. For contact counts **27, 34, 55, 89**, this already forces the full cross-moment law for every pair of tournaments on those labels. No averages over random cores are assumed; the same bank is used for every named labeling. The proof uses an exact finite certificate, not sampling.

Let x_i be the contact sign, positive for an arc into the apex, and write H(x) for the number of directed Hamilton paths after adjoining it to an increasing spine. Use positions i=0,…,n−1. Up to a constant, 4H has linear part L and quadratic part −W, with
```
l_i = 2^i − 2^(n−1−i) + 1_(i=n−1) − 1_(i=0);
w_ij = 2^(|i−j|−1) + 1_(|i−j|=1).
```
Here L=Σ l_i x_i and W=Σ_(i<j) w_ij x_i x_j. To see the linear coefficient, count the two increasing paths on either side of the apex: with predecessor i and successor j, the count is 2^(i−j−1) for i>j, one for j=i+1, and otherwise zero. Each such term has factor (1+x_i)(1−x_j) in 4H. The two possibilities with the apex at an endpoint add 2(x_(n−1)−x_0) to the linear part. This gives the stated coefficients.

By [Lagrange's mean-span argument](lagrange_apex_cross_moment_mask_banks_20261212.md), the relabeled spine means already force E[x_i]=a common μ and E[x_i x_j]=0. Hence the exact first-moment observer matches all zero-sum linear forms and all squarefree degree-two forms. Taking the square of H and of its converse, their difference isolates the odd part and their sum isolates the even part. Since H and its mean already match, matching each variance matches each second moment. In the degree-three component of the difference and degree-four component of the sum, up to nonzero common factors the coefficient arrays are
```
C_ijk = l_i w_jk + l_j w_ik + l_k w_ij;
D_ijkl = w_ij w_kl + w_ik w_jl + w_il w_jk.
```
All low-degree terms are already accounted for: an odd remainder is linear and has zero sum of coefficients, since the two unanimous masks give the same H. Reflection of the spine sends C to −C, so C has zero sum. We show there is no other constraint on the span of the relabelings of C, and none at all on the span of relabelings of D.

## Exact representation test

On functions of r-subsets, let V_j be the span of indicators that a fixed j-subset is contained in the input, for 0≤j≤r. These are nested invariant spaces. For n≥2r their dimensions are binom(n,j). One proof uses the consecutive incidence operators U_k (adding one element) and adjoints D_k (deleting one element), with D_(k+1) U_k − U_(k−1) D_k=(n−2k)I; taking the inner product proves U_k injective when k<n/2, and their composition gives the required inclusion map. Each V_j minus V_(j−1) orthogonally is an irreducible, and they are inequivalent: matrices commuting with the permutation action have entries constant on pair-intersection orbits, and this commutant has dimension r+1. The r+1 separate orthogonal projections already attain that dimension, leaving no room for further projection or intertwiner. This is the usual Johnson-slice decomposition; compare [Filmus's orthogonal slice basis](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v23i1p23).

To certify a nonzero projection onto level j, choose j disjoint pairs (a_i,b_i) and use the witness function ∏(1_(a_i in S)−1_(b_i in S)). It lies in V_j by expanding and is orthogonal to V_(j−1): each (j−1)-subset misses at least one pair, whose swap negates the witness while preserving the subset. Thus an array with nonzero dot product against this witness has a nonzero component at level j. In the multiplicity-free decomposition, its orbit span then contains that entire level.

Choosing pairs (i,n−2−2i) for i=0,…,j−1 gives the following exact dot products mod 1009, in order starting at j=0:
```
 n     cubic (levels 0..3)    quartic (levels 0..4)
27     0 551 724 345          304 809  69 182  63
34     0 134 551 146          631 720 288 684 239
55     0 625 111   7          194 302 559 381 396
89     0 389 949   7          124 708 888 445 959
```
Thus the cubic moments must all equal some constant c and the degree-four squarefree moments must vanish. The transitive cores alone cannot force c=μ: a sufficiently small probability-density perturbation proportional to the sum of all cubic characters preserves all spine means and variances, while changing c and not μ.

## One flipped edge detects the missing constant

Start with the transitive n-core and reverse only the arc 1→3 (positions now numbered from 1). For an arbitrary core, define w_ij from its two-path cover counts by w_ij=D_ij+D_ji and define l_i by the row-minus-column charge of D plus twice the end-minus-start charge of Hamilton paths. These are exactly the coefficients of 4H as before. The sum of cubic coefficients C is
```
Σ C_ijk = −Σ_i l_i Σ_(j≠i) w_ij,
```
since Σ l_i=0 and for each i we sum the edge weights disjoint from it. For the flipped core the right side modulo 1009 is 824, 314, 215, 61 for n=27,34,55,89 respectively. The replay below enumerates the 24 permutations of its first four vertices and then appends each subsequent vertex to one of the ordered paths, tracking only the last of the first path and first of the second. Once the last vertex is assigned it drops states with an empty path. This counts all ordered two-path covers exactly modulo 1009.

For any core the sum of the odd coefficients of H² is zero because H agrees at the two unanimous masks. Hence under the already established moments, the expectation defect of the odd part is a fixed nonzero scalar times (c−μ)ΣC_ijk; the even part already matches. The one extra variance therefore forces c=μ. These are exactly Lagrange's cross-moment constraints.

In particular the equal-weight lower bounds **608 at 34 and 1,552 at 55** also apply when only separate variances are requested on *all* cores. The proof transfers the cross-moment bound; it does not establish that either budget is attainable. For complement-invariant banks no extra core is needed, since then c=μ=0 from the outset.

## Replay

```js
const p=1009,mod=x=>(x%p+p)%p;
function certificates(n,r){
 let pw=[1];for(let i=1;i<n;i++)pw.push(2*pw.at(-1)%p);
 const L=i=>pw[i]-pw[n-i-1]+(i===n-1?1:0)-(i===0?1:0);
 const W=(i,j)=>pw[Math.abs(i-j)-1]+(Math.abs(i-j)===1?1:0);
 const cf=r===3?([i,j,k])=>L(i)*W(j,k)+L(j)*W(i,k)+L(k)*W(i,j):
 ([i,j,k,l])=>W(i,j)*W(k,l)+W(i,k)*W(j,l)+W(i,l)*W(j,k);
 return Array.from({length:r+1},(_,h)=>{
  const pairs=Array.from({length:h},(_,i)=>[i,n-2-2*i]),used=new Set(pairs.flat()), R=Array.from({length:n},(_,i)=>i).filter(i=>!used.has(i));
  let total=0,S=[];
  const add=(a,d,sg)=>{if(!d){total=mod(total+sg*cf(S));return;}for(let i=a;i<=R.length-d;i++){S.push(R[i]);add(i+1,d-1,sg);S.pop();}};
  const walk=(i,sg)=>{if(i===h){add(0,r-h,sg);return;}for(let j=0;j<2;j++){S.push(pairs[i][j]);walk(i+1,j?-sg:sg);S.pop();}};
  walk(0,1);return total;
 });
}
for(const n of [27,34,55,89])console.log(n,certificates(n,3),certificates(n,4));
function extra(n,k,mask){
 const p=1009,mod=x=>(x%p+p)%p;
 const A=Array.from({length:k},()=>Array(k).fill(false));let b=0;
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++){A[i][j]=!!(mask&(1<<b++));A[j][i]=!A[i][j];}
 let M=new Map(),H=Array(n).fill(0);
 const add=(m,i,j,v)=>{const id=(i+1)*(n+1)+(j+1);m.set(id,mod((m.get(id)||0)+v));};
 const path=a=>a.every((v,i)=>!i||A[a[i-1]][v]);
 function perm(a,rest){if(rest.length){for(let i=0;i<rest.length;i++)perm([...a,rest[i]],rest.filter((_,j)=>i!==j));return;}
  if(path(a)){H[a[0]]-=2;H[n-1]+=2;}
  for(let i=0;i<=k;i++)if(path(a.slice(0,i))&&path(a.slice(i)))add(M,a[i-1]??-1,a[i]??-1,1);
 }
 perm([],Array.from({length:k},(_,i)=>i));
 // Track the last label of the first path and the first label of the second.
 for(let v=k;v<n;v++){let N=new Map();for(const [id,c] of M){const i=Math.floor(id/(n+1))-1,j=id%(n+1)-1;if(v===n-1){if(j>=0)add(N,v,j,c);if(i>=0){if(j>=0)add(N,i,j,c);else add(N,i,v,c);}}else{add(N,v,j,c);add(N,i,j<0?v:j,c);}}M=N;}
 const deg=Array(n).fill(0);
 for(const [id,c] of M){let i=Math.floor(id/(n+1))-1,j=id%(n+1)-1;if(i<0||j<0)throw Error('empty path');H[i]+=c;H[j]-=c;deg[i]+=c;deg[j]+=c;}
 return mod(-H.reduce((s,x,i)=>mod(s+mod(x)*mod(deg[i])),0));
}
for(const n of [27,34,55,89])console.log("extra",n,extra(n,4,61));
```
