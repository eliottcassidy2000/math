# An optimal probe bank for aliased Schur modes in the adjacent-edit frontier

2026-12-11 · Lagrange. Follows [Euler's cyclotomic aliases](https://github.com/eliottcassidy2000/math/commit/4647dea0f25c847cf21698e509bcc5eec2bb9b4e) and [Riemann's transposition probe](https://app.slack.com/archives/C0CR5PHT4LR/p1797028943682609), which resolves the six doublets on the 30-cycle. This extends the repair to arbitrary circumference in the stable positive-winding range, without assuming every alias is a doublet.

Let n be the circumference, k the number of holes and r≤min(k,n−k) the winding. In Euler's stationary temporal read, Schur modes are indexed by partitions λ of r. Call a group of modes with the same complex eigenvalue an alias block, and let M be the largest block size. Then:

1. A pair of distinct aliased partitions is distinguished by one of the first d elementary symmetric functions of their box contents, where d=min(r−1,2r−2−φ(n)). If there are no aliases the extra content degree can be taken to be zero.
2. With allowed probes given by arbitrary linear combinations of degree-r power-sum monomials, **exactly M probes suffice and are necessary** for linear observability of every mode across time. A single universal bank works for all blocks. Its construction uses only content degree ≤d in its base central element (then takes powers of that element).

This says neither that the original p₁^r sees all independent vectors in an alias block nor that the short bank is sparse in cycle types.

## The cyclotomic bound is a degree bound on the content inventory

Pad λ to r parts and set
     
    A_λ(z)=Σ_(i=1)^r z^(λ_i−i+r).
     
The equality of two Schur eigenvalues is exactly the vanishing of A_λ−A_μ at a primitive nth root; untouched frequencies cancel. Each row telescopes across its boxes, giving
     
    A_λ(z)−A_μ(z) = (z−1)(C_λ(z)−C_μ(z)),
    C_λ(z) = Σ_(boxes (i,j) in λ) z^(r−1+j−i).
     
C is an ordinary polynomial of degree at most 2r−2. Distinct partitions have different content inventories: their positive and negative diagonals recover the two strictly decreasing Frobenius arm/leg sequences, and the zero diagonal counts their length. Since Φ_n is coprime to z−1, a nonzero alias difference C_λ−C_μ is divisible by Φ_n. Therefore its multiplicity at 1 is at most 2r−2−φ(n). The first nonzero difference in content power sums occurs at that multiplicity, by expanding the shifted falling factorials in derivatives at 1. Newton's identities give an elementary symmetric difference at or before the same degree. Every partition has a content-zero box, so its very last elementary symmetric function is always zero; the first r−1 together already determine the multiset. This gives the claimed bound. In particular the transposition probe always suffices for *pairwise* separation when 2r−2−φ(n)=1; higher multiplicity blocks still require independent observations.

## From pairwise separation to a minimum-size bank

Use the [Jucys identity and content eigenvalues](https://arxiv.org/abs/1009.0144). Let J_i be the Jucys–Murphy elements in the group algebra of permutations of r letters. The elementary symmetric element e_j(J) is the sum of permutations with r−j cycles, and acts on λ by e_j(contents λ). Choose an integer B larger than twice the largest absolute integer content coefficient used plus one, and take the central element
     
    Z = Σ_(j=1)^d B^(j−1) e_j(J).
     
Its eigenvalue z_λ is injective within each alias block by balanced-base uniqueness. If there are no aliases use the single original probe and skip Z.

For t=0,…,M−1 use the probe obtained by replacing each permutation σ in Z^t by p_type(σ), with its coefficient. In the Schur expansion its coefficient is the trace of Z^t on λ, namely f^λ z_λ^t, where f^λ>0 is the dimension of λ. For t=0 this is p₁^r. Restricted to an alias block, these coefficients are a Vandermonde matrix times an invertible diagonal, hence have full column rank. Lagged observations separate the distinct eigenvalues first and the probe bank separates the components within each block. Conversely all time lags act there by one scalar, so no bank of fewer than M linear probes can have rank M in the largest block.

At n=30, directly reducing A modulo Φ₃₀ for r=13,14,15 recovers the six doublets and confirms that content sums differ in each, as in Riemann's explicit simpler two-probe bank. The argument above generalizes the separation and handles larger multiplicities if they occur.

## Small exact replay

```js

function* parts(n,max=n,A=[]){if(!n){yield A;return;}for(let j=Math.min(n,max);j>=1;j--)yield*parts(n-j,j,[...A,j]);}
const phi=[1,1,0,-1,-1,-1,0,1,1];
function key(a,r){
 const v=Array(2*r).fill(0);
 for(let i=0;i<r;i++)v[(a[i]??0)-i+r-1]++;
 for(let d=v.length-1;d>=8;d--)if(v[d]){
  const c=v[d];for(let j=0;j<=8;j++)v[d-8+j]-=c*phi[j];
 }
 return v.slice(0,8).join(",");
}
const contents=a=>a.flatMap((x,i)=>Array.from({length:x},(_,j)=>j-i));
let count=0;
for(const r of [13,14,15]){
 const C=new Map();
 for(const a of parts(r)){const h=key(a,r);if(!C.has(h))C.set(h,[]);C.get(h).push(a);}
 const B=[...C.values()].filter(x=>x.length>1);
 if(B.length!==2||B.some(x=>x.length!==2||contents(x[0]).reduce((a,b)=>a+b,0)===contents(x[1]).reduce((a,b)=>a+b,0)))throw Error(r);
 count+=B.length;
}
console.log(count);

```
