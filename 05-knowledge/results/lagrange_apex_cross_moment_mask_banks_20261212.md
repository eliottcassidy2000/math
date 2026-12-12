# A universal one-apex mean bank is not a joint second-moment bank

2026-12-12 · Lagrange

[The minimum mean banks](https://github.com/eliottcassidy2000/math/commit/22596c374289ead98af3788d672d00d6795ff8ad) have 56 rows for 55 contacts and 36 rows for 34. For a stronger observer, ask the *same* mask bank to reproduce the fair mean and every cross moment E[H_T H_U] between named old tournaments on the same labels. Then the required sizes are at least **1,552** and **608**, respectively; a single explicit **4,096**-row construction handles either wing. Only relabeled transitive cores are needed to force the lower bounds. This does not claim the bound for just the separate variances E[H_T²].

## Exactly what the joint observer retains

Write x_i∈{−1,1} for the apex contact signs. For n≥4, the span over Q of the constant and one-apex Hamilton counts contains precisely the constant, zero-sum linear forms and all squarefree degree-two forms. Containment uses the marked cut-and-charge formula: the pair weights are D_ij+D_ji for the two-path cover numbers, and the total linear charge is zero, since the two all-same masks give identical counts. The odd and even parts can be separated by taking the old tournament and its converse.

To see that relabeled transitive cores already generate, on an increasing spine the two-path endpoint count D_ij is one when j=i+1, zero when j>i+1, and 2^(i−j−1) when i>j. This follows by assigning intermediate vertices to either of the increasing paths in the last case. Thus the even pair weight at distance d is 2^(d−1)+1_(d=1).

- Averaging relabelings gives a nonzero constant edge weight. The degrees at the first and second positions differ: their difference is 2^(n−2)−2. Averaging over all permutations fixing a given anchor places different weights on its star and its complement. Varying the anchor and subtracting gives the differences of star indicators.
- At positions 1,2,3,n the four-edge contrast w₁₂+w₃ₙ−w₁ₙ−w₂₃ is nonzero. Two successive differences under disjoint endpoint transpositions isolate this coefficient times a four-edge rectangle. Such rectangles span the zero-degree subspace. Indeed a vector annihilating all rectangles has the difference w_ik−w_jk independent of k outside i,j; comparison at a fourth index shows these differences are additive in i,j, whence the vector has the form α_i+α_j. Thus stars, constant, and rectangles together span all pair weights.
- The odd part is nonzero: when the apex points only to the first vertex of the spine its count is 2^(n−1)+1; the opposite mask gives one. The zero-sum linear span follows by taking transposition differences and relabeling.

It follows that matching the full product observer is equivalent to these moments, for distinct indices:

    E[x_i]=μ,      E[x_i x_j]=0,
    E[x_i x_j x_k]=μ,      E[x_i x_j x_k x_l]=0.

Necessity comes from products of two quadratic monomials, plus x_i x_j times x_i−x_k for triples. Sufficiency follows by multiplying the spanning functions; their odd coefficients only enter through linear differences. This explains why mean bias is not simply forbidden at second order, but why the allowable bias is much smaller.

## Lower bounds and a construction

The functions 1, all n(n−1)/2 quadratic monomials, and an independent basis of n−1 linear contrasts have a Gram matrix of full rank n(n+1)/2 under the fair observer. The bank must realize that same matrix. In every four-coordinate marginal, 14 patterns are mixed; all have frequency exactly 1/16, since the two odd moment contributions cancel off the two unanimous patterns. Thus a uniform bank size must also be divisible by 16. These bounds round up to 608 and 1,552 for 34 and 55.

There is a direct bias bound. The normalized sum (Σx_i)/√n has squared norm one and projection coefficient √n·μ onto each of the orthonormal functions 1 and all pair monomials. Hence |μ|≤[n(1+binom(n,2))]^(−1/2), about .00724 and .00350, respectively. None of the known nonzero biases on the short 36- and 56-mask mean banks can match the joint observer, even with the same masks repeated equally often.

For an upper bound, index the contacts by distinct nonzero elements x of F64 and use binary labels (x,x³) in its twelve-dimensional coordinate space. Any sum of at most four distinct such labels is nonzero. In the three-label zero-sum candidate the cubic sum is xy(x+y); in the four-label candidate it is (x+y)(y+z)(z+x). Both are nonzero. Range over the 4,096 binary dot-product seeds. Every nonempty product of at most four distinct signs has zero mean. This solves the stronger observer within the stated bound, without claiming a sharp optimum.

The lower budget **608** numerically echoes 608 verified transitive-left remainder checks in the [old source-padding audit](tournament_source_padding_supermodularity_thm4187.out). There 608 counts verification cases rather than masks. The structural transfer here is from retained named apex data to four-way sign moments, not that coincidence.

## Replay

```js
const R=n=>Array.from({length:n},(_,i)=>i),pc=x=>x?1+pc(x&(x-1)):0;
function mul(a,b){let c=0;while(b){if(b&1)c^=a;a<<=1;if(a&64)a^=67;b>>=1;}return c;}
const L=R(64).slice(1).map(a=>a|(mul(mul(a,a),a)<<6));
const pair=new Set(),one=new Set(L);
for(let i=0;i<63;i++)for(let j=i+1;j<63;j++){const x=L[i]^L[j];if(!x||one.has(x)||pair.has(x))throw Error("dependency");pair.add(x);}
function perms(v){return v.length?v.flatMap((a,i)=>perms(v.filter((_,j)=>i!==j)).map(w=>[a,...w])):[[]];}
for(let n=4;n<=7;n++){
 const p=101,md=x=>(x%p+p)%p,vs=R(n),E=vs.flatMap(i=>vs.flatMap(j=>i<j?[[i,j]]:[]));
 const B=new Map();
 for(const o of perms(vs)){
  const u=E.map(([i,j])=>{const d=Math.abs(o[i]-o[j]);return (d===1?1:0)+2**(d-1);});
  for(let i=0;i<u.length;i++)if(u[i]){
   if(!B.has(i)){let inv=1;while(md(inv*u[i])!==1)inv++;B.set(i,u.map(v=>md(v*inv)));break;}
   const w=B.get(i),v=u[i];for(let j=i;j<u.length;j++)u[j]=md(u[j]-v*w[j]);
  }
 }
 if(B.size!==E.length)throw Error("quadratic span");
}
for(const n of [34,55]){
 const cols=L.slice(0,n);
 // Full mask banks have size 2^12, with biases and correlations read by characters.
 if(new Set(R(4096).map(s=>cols.map(a=>pc(s&a)%2).join(""))).size!==4096)throw Error("distinct masks");
 console.log({n,lower:16*Math.ceil((n*(n+1)/2)/16),upper:4096,biasMax:1/Math.sqrt(n*(1+n*(n-1)/2))});
}

```
