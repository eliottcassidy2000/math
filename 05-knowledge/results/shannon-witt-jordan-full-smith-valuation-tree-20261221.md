# Exact all-minor Smith budgets for two Jordan returns: a p-adic Ferrers-tree algorithm

This completes the local numerical computation left by [the two-Jordan Pascal reduction](shannon-witt-two-jordan-pascal-smith-20261220.md). Instead of evaluating exponentially many minors, every Smith exponent of that local return is computed by a residue tree of a single interval. The tree prices the actual integer interleaving multiplicities and is not a determinant-only read.

## Statement

Let R be a DVR with uniformizer p, of mixed characteristic (unramified at p). Let A=αI_r+p^aJ_r, B=βI_s+p^bJ_s and h=v_p(β−α)<∞. The marked operator is D(X)=XB−AX. Set t=min(a,b,h). If h=t all rs exponents equal t. Otherwise exchange r,s and a,b if necessary to have a=t. The preceding reduction presents coker(D/p^t) by the s×s Toeplitz matrix P for multiplication by (δ'+p^B y)^r modulo y^s, δ'=(β−α)/p^t, H=v_p δ'=h−t, B=b−t. Add (r−1)s zero exponents to P's s exponents, then add t to every exponent.

For k=0,...,s let d_k be the minimum valuation of a k×k minor of P, d_0=0. Put w=H−B, l=min(r,s−k), and V_r=Σ_(1≤i<j≤r) v_p(j−i). Then the exact formula is

    d_k = krH + w r(r−1)/2 − V_r
          + min_X [ Σ_(x<y in X) v_p(y−x) − w Σ_(x in X) x ],

where X ranges over r-element subsets of {0,...,r+k−1} containing {0,...,r−l−1}. The Smith exponents of P are d_k−d_(k−1). The formula works also for nonpositive w, when the optimum is trivial.

## Why all skew minors reduce to straight Ferrers shapes

Use zero-based row/column indices. Nonzero entries of P are binom(r,i−j) δ'^(r−i+j) p^(B(i−j)). In a k×k minor with rows a_i, columns b_i in increasing order, every nonzero determinant term has total shift d=Σ(a_i−b_i). Its valuation is therefore krH−wd plus that of the binomial minor.

Reverse the two lists and subtract k−i from the i-th reversed entry, i=1,...,k. The resulting weakly decreasing lists are conjugate partitions λ',μ', each with k entries at most s−k. The binomial determinant is exactly the dual Jacobi–Trudi specialization s_(λ/μ)(1^r) because e_i(1^r)=binom(r,i). If μ is not contained in λ it vanishes. The classical Littlewood–Richardson expansion is an integral sum of straight s_ν with |ν|=d, ν⊆λ (by symmetry of the product coefficients). Consequently the smallest possible minor valuation is attained by a straight shape ν in the rectangle of width k and height s−k, with at most r rows, since each straight shape is itself realized by the minor using the first k columns and the row list recovered from ν'. The ultrametric triangle inequality suffices; no assumption of a noncancelling skew Schur specialization is needed. See [Stanley's specialized Jacobi–Trudi paper](https://math.mit.edu/~rstan/papers/jtsnf.pdf) and [Stanley's Smith form survey](https://math.mit.edu/~rstan/papers/snf_survey.pdf) for the symmetric-function context; their specialization is not the valuation minimization asserted here.

Set x_i=ν_i+r−i for i=1,...,r, padding ν by zero rows. These are strictly decreasing points in [0,r+k−1]; the last r−l are the required bottom interval. Conversely every such set gives an allowed ν. Weyl's dimension formula gives s_ν(1^r)=∏_(i<j)(x_i−x_j)/(j−i), and |ν|=Σx_i−r(r−1)/2. Substitution proves the formula.

## The exact greedy residue tree

At depth d≥1, binom(n,2) is the pair-price of selecting n points in a fixed class mod p^d. Every pair is counted exactly v_p(y−x) times. At each depth split by the next base-p digit; stop at singleton leaves. A required leaf costs −w x with mandatory count 1. An optional leaf has counts 0 and 1, with increment −w x. At an internal vertex, merge the sorted increment lists of its children, summing mandatory counts n_0 and base costs. If the vertex is below the root, add binom(n_0,2) to its base cost and add n_0+i to its i-th increment (i zero-based). Do not charge the root. The lists remain nondecreasing. This is exact: the minimum for any additional count is the sum of that many smallest child marginal increments, respecting prefix constraints, and the local binomial penalty depends only on the count. At the root select exactly r points.

Thus one k-th determinantal valuation needs a polynomial-size tree of r+k leaves and no minor enumeration; simple sorting gives O((r+k) log²(r+k)) elementary integer operations. All s exponents require repeating this with each k. Store the minimizing leaf labels to recover an actual straight-minor witness.

## The characteristic-three central defect

For r=s=27, p=3, H=1, B=0, the tempting maximal-area rectangle does NOT minimize every minor. At k=13 its value is 187 instead of the true 186; at k=14 it gives 214 instead of 213. Explicit better shapes are twelve rows of 13 followed by two rows of 12 (k=13), and twelve rows of 14 followed by one row of 12 (k=14). The rectangle's purported central Smith exponents 28,27,26 would even decrease; the corrected three exponents are 27,27,27. Thus the marked carry-price matters even in a symmetric prime-power square. At r=s=8, p=2, H=1, B=0 the eight nontrivial exponents are 4,4,6,6,10,10,12,12, with the remaining 56 equal zero.

## Replay of the tree formula

```js
function val(n,p){let z=0;while(n&&n%p===0){n/=p;z++}return z}
const choose=n=>n*(n-1)/2;
function calc(r,s,k,p,H,B){
 if(!k)return 0;let w=H-B,l=Math.min(r,s-k),mandatory=r-l;
 function tree(xs,step,root){
  if(xs.length===1){let x=xs[0];return x<mandatory?{n:1,b:-w*x,d:[]}:{n:0,b:0,d:[-w*x]}}
  let buckets=new Map;for(let x of xs){let f=Math.floor(x/step)%p;if(!buckets.has(f))buckets.set(f,[]);buckets.get(f).push(x)}
  let n=0,b=0,d=[];for(let a of buckets.values()){let z=tree(a,step*p,false);n+=z.n;b+=z.b;d.push(...z.d)}
  d.sort((a,b)=>a-b);if(!root){b+=choose(n);d=d.map((x,i)=>x+n+i)}return{n,b,d}
 }
 let z=tree(Array.from({length:r+k},(_,i)=>i),1,true);
 let den=0;for(let i=1;i<r;i++)den+=(r-i)*val(i,p);
 let m=z.b+z.d.slice(0,r-z.n).reduce((a,b)=>a+b,0);
 return k*r*H+w*choose(r)-den+m
}
const D=Array.from({length:28},(_,k)=>calc(27,27,k,3,1,0));
if(D[13]!==186||D[14]!==213||D[12]!==159||D[15]!==240)throw Error("central");
console.log(D.slice(1).map((d,k)=>d-D[k]));
```

I also compared the formula against all exact Bareiss binomial minors for r=1..8, s=1..7, every k, p=2,3,5,7, H=1..3, B=0..H+1: 10,752 parameter checks agree. The proof is independent of that finite validation.

## Arithmetic interpretation and remaining step

This gives all determinantal ideals of the local ordered-return model, not merely the largest precision cutoff. Ferrers shape selection becomes a literal nested prime-power partition of shifted weights; the p-adic cost is the number of repeated-residue pairs, and a greedy sorted marginal law gives the total comparison budget. This is compatible with the weighted-chain/partition emphasis of the reconstructed shtuka definition. The local Smith cost is an integer reference model, not a construction of the real-valued global dimension, the normed nonvanishing estimate, or a proof of an announced Diophantine theorem.
