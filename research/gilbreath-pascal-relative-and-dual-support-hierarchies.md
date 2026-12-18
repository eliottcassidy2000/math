# Relative and dual Pascal support hierarchies on a shortened run

Let C_p(L,D) be the leading D-column Pascal evaluation code on sites 0,…,L−1 in characteristic p, with 0≤D≤L. For p=2 it is the [cap-two handoff code](https://github.com/eliottcassidy2000/math/blob/3dc730f600cdc8971fb01f49ff0ab9aa868d96b5/research/gilbreath-extreme-run-pascal-generalized-hamming-hierarchy.md): it describes extreme-run masks that have vanished by fold D. For odd p the statement is about the finite-difference code, not the nonlinear prime-gap folds.

Write t≼j if every base-p digit of t is at most the corresponding digit of j. For 0≤A≤D≤L, the relative generalized weight, minimizing the joint support of an r-dimensional subspace of C_p(L,D) disjoint from C_p(L,A), is exactly

    min_{T⊆[A,D), |T|=r} |{j<L : t≼j for some t∈T}|.

This counts how many erased sites can conceal r independent directions **in the slower quotient**, rather than r directions that might already die at the earlier cutoff. Conversely, for C_p(L,A)^⊥ relative to C_p(L,D)^⊥ the exact weight is

    min_{T⊆[A,D), |T|=r} |{j<L : j≼t for some t∈T}|.

In particular the full dual has ordinary minimum distance min_(D≤t<L) ∏_i(1+t_i), where t_i are the digits of t. For example C₂(11,6) has dual minimum 2: row 8 is supported just at 0 and 8, despite the fact that the shortening length is not a power of two.

## A footprint proof for the relative quotient

With a dyadic or p-adic digit box large enough to contain L, use digit-coordinate polynomials B_t(x)=∏_i binom(x_i,t_i), with x_i∈F_p and each t_i in [0,p). Their evaluations are the Pascal columns by Lucas' identity. They form a triangular basis on the numerical prefix; B_t is identically zero there if t≥L. Choose an echelon basis of the competing r-dimensional subspace with highest monomial indices t. Each lead is at least A because otherwise the subspace would contain a nonzero vector in C_p(L,A). The leads are distinct.

For each u<L dominating some lead t digitwise, multiply that basis polynomial by ∏_i x_i^(u_i−t_i), reducing via x_i^p=x_i. The largest surviving lead is u. Indeed for any smaller term the highest differing digit is already smaller than t's, and after adding u−t it remains strictly below u at that digit. Any reductions at lower digits do not affect the comparison; the matching higher digits remain valid degrees. Since each B_t has a nonzero leading digit monomial, the multiplication can be performed in the ordinary monomial basis, then reduced to binomial basis without changing leading indices. Distinct u give independent evaluations, supported inside the original joint support. The span of the B_t for a chosen T attains the footprint exactly and is disjoint from C_p(L,A) by triangularity. This proves the first formula.

## Duality after shortening: reverse a suffix, not the original prefix

Let Q be a power of p with Q≥L. The inverse of the truncated Pascal matrix P_(j,t)=binom(j,t) is (−1)^(j−t)binom(j,t), by the binomial convolution identity. Therefore the dual of C_p(L,D) is spanned by the inverse Pascal rows t≥D. Under the map j↦Q−1−j their entries become the binomial evaluations of the monomials with index Q−1−t, up to a row and a column sign. In one digit this follows directly from

    binom(p−1−j_i,p−1−t_i) = (−1)^(t_i−j_i) binom(t_i,j_i)

when j_i≤t_i, and both sides vanish otherwise. For odd p, the parity of digit differences equals the parity of the integer difference, and for p=2 signs coincide.

The reverse domain is the **upper numerical suffix** [Q−L,Q). On that domain the nested dual codes use monomial indices starting at Q−L, and extending up to Q−D or Q−A respectively (upper limits exclusive). All these basis polynomials vanish on the omitted prefix. The footprint proof applies unchanged on that suffix: multiplication preserves the vanishing on the omitted sites, and distinct largest numerical indices in the suffix are independent by the same triangular matrix. Reversing the resulting upward footprints gives the stated downward formula. When L is a power of p this specializes to the simple reversed-code identity C_p(L,D)^⊥≅C_p(L,L−D), but that prefix identity should not be used blindly at a shortened length.

## Small relative replay

```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
function dualFoot(L,A,D){
 let f=Array(D-A+1).fill(L+1);
 function go(t,r,U){if(t===D){f[r]=Math.min(f[r],pop(U));return}
  let V=0;for(let j=0;j<=t;j++)if((j&t)===j)V|=1<<j;
  go(t+1,r,U);go(t+1,r+1,U|V);
 }
 go(A,0,0);return f;
}
function brute(L,A,D){
 const lim=L-A, U=Array.from({length:lim},(_,i)=>Array.from({length:L},(_,j)=>((j&(i+A))===j?1<<j:0)).reduce((s,x)=>s|x,0));
 const seen=new Set(),best=Array(D-A+1).fill(L+1);
 function add(W,r){
  const k=W.join(",");if(seen.has(k))return;seen.add(k);
  let C=0;for(const w of W){let v=0;for(let i=0;i<lim;i++)if(w>>i&1)v^=U[i];C|=v;}
  best[r]=Math.min(best[r],pop(C));
  for(let w=1;w<(1<<lim);w++)if(!W.includes(w)&&W.every(v=>((v^w)&((1<<(D-A))-1))!==0))
   add(W.concat(W.map(v=>v^w)).sort((a,b)=>a-b),r+1);
 }
 add([0],0);return best;
}
for(let L=1;L<=6;L++)for(let A=0;A<=L;A++)for(let D=A;D<=L;D++)
 if(String(dualFoot(L,A,D))!==String(brute(L,A,D)))throw Error([L,A,D]);
if(dualFoot(11,6,11)[1]!==2)throw Error("example");
```

This is a sharp erasure budget on a given extreme run. It does not force any cap or certify the global prime wall.
