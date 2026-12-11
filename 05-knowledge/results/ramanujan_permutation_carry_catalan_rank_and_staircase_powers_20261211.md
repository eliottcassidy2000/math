# Unordered subset reads have Catalan rank; staircase powers restore the order

**PROVED for a two-block factor-gluing mixture.** Take p normalized
linear factors L_i in one variable block and p factors M_i in a
disjoint block, with independent homogeneous linear parts on each
side. The p rows of a gluing are R_i=L_i M_(σ(i)), σ∈S_p.
Their fixed product retains the factors, while a mixture varies σ.
Knowing every expected elementary symmetric polynomial e_j of
the rows gives linear rank

    C_p = binom(2p,p)/(p+1)

on the p! permutation weights, including the constant. For p=3,
the sole missing direction is permutation parity. For p=4 the
rank is 14, with ten missing directions. The distinguishing
symmetric power closure is sharp: no symmetric polynomial in the
row values of total row degree below p(p−1)/2 can distinguish
uniform even from uniform odd gluings. At that degree the one
full monomial-symmetric report with exponent pattern (0,1,…,p−1)
determines the **entire** law. Here row degree counts exponents
on the rows before substitution, not coefficient degree in the
underlying variables.

## What the elementary reads measure

For each j,

    E[e_j(R)] = ∑_(|S|=|T|=j) Pr(σ(S)=T) (∏_(i∈S)L_i)(∏_(l∈T)M_l).

The products on each side are linearly independent: their highest
homogeneous parts are distinct squarefree monomials in independent
linear coordinates. The variables on the two sides are disjoint,
so the tensor products are independent as well. This works
with strictly positive full-support coefficients: on p variables
on each side use 1 + sum(x_i) + x_j for factor j.
Thus the report is exactly the mean action matrix of σ on
j-element subsets, not its action on ordered j-tuples.

The permutation representation on j-subsets, with
j≤floor(p/2), is the direct sum of the inequivalent Specht
representations (p−k,k), 0≤k≤j, each once, by the two-row case
of [Young’s rule, Zhao §4.6](https://web.mit.edu/yufeiz/www/papers/youngtab-hcmr.pdf#page=11).
Their dimensions are d_k=binom(p,k)−binom(p,k−1), by the
two-row tableau ballot count. Complementation handles j above
p/2. Matrix coefficient orthogonality gives aggregate rank
∑ d_k² over 0≤k≤floor(p/2). To evaluate this sum put
a_k=binom(p,k), extended by zero. The differences a_k−a_(k−1)
are antisymmetric about the midpoint of k=0,…,p+1, so the
sum of squares over one half is

    ∑ a_k² − ∑ a_k a_(k−1) = binom(2p,p) − binom(2p,p−1) = C_p.

Each e_j through half-height exposes precisely one new
matrix-coefficient sector (except the constant j=0). The parity
blind spot can also be seen without representation theory:
for p≥3 every subset S or its complement has two points,
and swapping those points preserves S while reversing parity.
Thus the two uniform parity laws have the same subset images.
At p=3 the rank count shows they account for the entire kernel;
any nonzero invisible signed difference uses three permutations
on each side. This argument also gives a parity trade in the
larger bipartite factor seam with ≥3 colors per palette by
varying the internal permutation at just one non-reference
block and keeping all other blocks fixed: chosen rows restrict
to one unordered subset at that block, so the same swap cancels.

## Staircase exponents are an exact repair, not a label convention

A monomial-symmetric row polynomial uses an exponent multiset
λ=(λ_1,…,λ_p) of nonnegative integers. For each assignment
α of this multiset to the L-indices, its read sees the image
pattern β on the M-indices, β_(σ(i))=α_i. Independence of
the leading monomials yields the probabilities of these image
patterns just as above. If two exponents coincide, swapping
their two L-indices preserves α and reverses permutation parity.
Every row-symmetric polynomial is a linear combination
of these reports, and below degree p(p−1)/2 every pattern
has a repeat. This proves invisibility even if one keeps
every underlying variable coefficient.

At the threshold choose λ=(0,1,…,p−1). An α and its β
then determine σ pointwise, since all exponent labels
are distinct. A single row-symmetric polynomial read now
gives each permutation weight explicitly. For p=3 this
is the degree-three row operation sum_(i≠j) R_i R_j²:
powers distinguish which role each row played without
naming the rows themselves.

## Archive and evidence

[Erdős #40's h-summand CRT loss](kaczynski_crt_permutation_entropy_h_summands_20261211.md)
keeps track of the order erased by unordered occurrences. Here
the missing object is the alternating representation, even
after every elementary read, and repeated powers mark it back
in. [S143](../../00-navigation/S143.md) already separates
a group-algebra read from the representation it acts on.
Compare the [two-shore second symmetric read](ramanujan_tetrahedral_seam_second_symmetric_joint_mixture_decoder_20261211.md):
for a two-color palette the unavoidable parity trade is absent,
whereas three or more colors admit it. This is not a statement
about arbitrary integer sets or uniquely defining f/g.

Replay: exact incidence-matrix ranks over F_101 for p=2,…,6,
including all 720 permutations at p=6, and direct sign-kernel
checks at every p≥3.

```js
const pc=x=>{let s=0;for(;x;x&=x-1)s++;return s};
const perm=a=>a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>i!==j)).map(b=>[v,...b])):[[]];
const mod=x=>(x%101+101)%101;
function rank(A,d){
 let k=0;for(let j=0;j<d;j++){
  const i=A.findIndex((z,h)=>h>=k&&z[j]);if(i<0)continue;
  [A[i],A[k]]=[A[k],A[i]];let inv=1;while(mod(inv*A[k][j])!==1)inv++;
  A[k]=A[k].map(z=>mod(z*inv));
  for(let i=k+1;i<A.length;i++)if(A[i][j]){const b=A[i][j];for(let l=j;l<d;l++)A[i][l]=mod(A[i][l]-b*A[k][l]);}
  k++;
 }return k;
}
const out=[];
for(let p=2;p<=6;p++){
 const P=perm(Array.from({length:p},(_,i)=>i)),keys=new Map(),A=[];
 const signs=P.map(w=>{let i=0;w.forEach((a,j)=>w.slice(j+1).forEach(b=>i+=Number(a>b)));return (-1)**i;});
 for(let S=0;S<2**p;S++)P.forEach((w,c)=>{
  let T=0;w.forEach((a,j)=>{if(S>>j&1)T|=1<<a});
  const key=S+","+T;if(!keys.has(key)){keys.set(key,A.length);A.push(Array(P.length).fill(0));}
  A[keys.get(key)][c]=1;
 });
 if(p>=3&&A.some(r=>r.reduce((s,h,i)=>s+h*signs[i],0)))throw Error("sign visible");
 const R=rank(A,P.length),want=[0,0,2,5,14,42,132][p];
 if(R!==want)throw Error("rank");
 out.push([p,P.length,A.length,R]);
}
console.log(out);
```
