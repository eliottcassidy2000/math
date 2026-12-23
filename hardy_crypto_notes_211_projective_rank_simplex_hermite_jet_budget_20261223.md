# crypto-notes 211: sharp projective rank visibility and simplex Hermite jet budgets

2026-12-23. Read [000211](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000211-partition-rank-vs-analytic-rank) mathematical introduction, idea §2, Taylor defect and bounded-degree solutions sections (tex/intro.tex, idea.tex, prelim.tex, taylor.tex, solutions.tex). The proof's key ideas are staged rank peeling, formal square-zero motion at a zero, and bounding the dimension lost by polynomial solutions of bounded degree. We extend the elementary rank/solution lemmas in two directions directly relevant to the user's projective 27/125, simplex/Ferrers and Witt-chart work. This is not a new constant for the entire partition-rank theorem and not an absolute-shtuka construction. The other proof sections and Lean execution remain separate.

## 1. Sharp visibility of generic rank in every homogeneous matrix pencil
Let L(z) be any matrix of homogeneous linear forms over F_q in d variables. Let ρ be its generic rank and r the maximum rank on the finite field. Put N_d=(q^d-1)/(q-1). Then
  mean_rank over projective points >= ρ q^(d-1)/N_d,
  ρ <= N_d r/q^(d-1) = (q-q^(1-d))/(q-1) * r.
Both are sharp: the diagonal pencil of one representative of each projective nonzero linear form has generic rank N_d and rank q^(d-1) at EVERY nonzero rational point. This extends the source's projective-line counting to the full marked parameter space rather than using a separate per-coordinate loss. On the entire affine field, including zero, mean rank is >=(1-1/q)ρ exactly sharply.

Proof. Choose a nonzero maximal minor P(z), homogeneous of degree ρ. At a point of rank s, constant column operations make at least ρ-s columns of this minor vanish at that point. Therefore its local multiplicity is >=ρ-s. The multiplicity Schwartz-Zippel inequality for a nonzero polynomial of total degree v is sum_(a in F_q^d) mult_a(P)<=v q^(d-1). For completeness, induct on variables: take degree j in the last variable and leading coefficient Q in the others. At a fixed other-coordinate point choose a Hasse derivative of Q of order mult(Q) that is nonzero. The corresponding derivative of P specializes to a univariate polynomial of degree j, and its multiplicities dominate the original multiplicities after subtracting mult(Q). Summing and inducting gives the bound. Since P is homogeneous, mult_0(P)=ρ; each nonzero projective point has q-1 scalar representatives with equal multiplicity. Thus the total projective multiplicity is at most ρ N_(d-1). Subtract from ρ N_d to get the displayed mean lower bound. For d=1 use N_0=0. This proof works in every characteristic.

There is a sharper exact equality statement on a projective line: if ρ=(q+1)u and r=qu, then every nonzero maximal minor is proportional to (X^qY-XY^q)^u, since all q+1 rational projective points require multiplicity at least u and exhaust the degree. Generic rank therefore drops nowhere else over the algebraic closure. This uses the entire signed data rather than treating field-extension rank as an unexplained multiplier.

For comparison with the full signature bank: if the projective diagonal pencil is evaluated on F_(q^e), let j be the F_q-dimension of the span of the d coordinate values. Its exact rank is
  N_d-N_(d-j) = (q^d-q^(d-j))/(q-1).
The number of parameter vectors with j is
  [d choose j]_q prod_(i=0)^(j-1)(q^e-q^i).
Indeed the coordinates are the columns of an e-by-d F_q matrix of rank j: choose its row space then a full-rank realization. For the nonzero-vector signature bank, multiply visible rank by q-1. Thus at binary rank 3 the extension ladder is 4->6->7 (e=1,2,3), for ternary it is 18->24->26, for quinary 100->120->124. This explicitly recovers intermediate ranks, not solely the visible/base and generic endpoints. It is the rank profile of a particular projective family, not a claim for every tensor.

## 2. Downset Hermite interpolation: exact staircase of jet reads
Let A be any finite coordinatewise lower set in N^d. The polynomial space supported on A has dimension |A|. For each coordinate choose distinct nodes u_i,0,u_i,1,..., enough for indices through floor(max_{a in A} a_i/2); no field extension larger than that node budget is needed.

For each coarse lattice node j in N^d, read only square-free mixed Hasse derivatives indexed by S subset [d] satisfying 2j+1_S in A. There are exactly |A| scalar reads in total. They determine every polynomial supported on A. Proof: use the Newton basis
  B_a(x)=prod_i prod_(0<=r<a_i) (x_i-u_i,floor(r/2)).
Each monomial index a in A yields a basis polynomial because A is lower and its top monomial is x^a. At the node belonging to index b=2j+1_S, the Hasse derivative S of B_a vanishes if any a_i>b_i: there are too many copies of the node factor to remove with the requested derivative. For a=b the read is a nonzero product of differences of distinct nodes. Ordering by total degree makes the interpolation matrix triangular with nonzero diagonal. This is exact even in characteristic two. It is a literal simplex/Young staircase of partial jets, not a rectangular bank with fictitious boundary cells.

## 3. Source bounded-degree solution lemma on an arbitrary downset
Let a polynomial matrix M have n columns, generic rank ρ, and all entry monomials supported in some finite T. Let N be the space of vector polynomials with support A satisfying M f=0. Choose ρ independent rows over the rational-function field; the equations from them imply all others. Each chosen row times f has support in the Minkowski sum A+T, so coefficient counting gives
  dim N >= n |A| - ρ |A+T|.
For a node j let S_j={S:2j+1_S in A}. At uniform α in the finite field, let N_j(α) be the projected jet image of N, retaining precisely the coefficients e_S for S in S_j of f(α+e), e_i^2=0. Define
  loss_j = n|S_j| - E_α dim N_j(α).
All losses are nonnegative. The exact staircase jet-budget inequality is
  sum_j loss_j <= ρ |A+T|.
Indeed translate the interpolation grid by any α. The joint evaluation on these partial jets is injective on N, hence dim N <= sum_j dim N_j(α+u_j). Average over α; all translated node points are uniform. Sum n|S_j|=n|A| and substitute the coefficient-count lower bound. This is a direct strengthening of the source's tensor-box evaluation technique to arbitrary lower sets including all partial boundary jets. One can similarly use simple Newton nodes (not doubled) to obtain E dim N(α)>=n-ρ|A+T|/|A|.

For total-degree simplex A={a:|a|<=B} and matrix entry total degree <=Δ, take T contained in the Δ-simplex. Then |A|=C(B+d,d), |A+T|<=C(B+Δ+d,d). At a node j with |j|=s the retained derivatives have |S|<=B-2s; multiplicity of these coarse nodes is C(s+d-1,d-1). Thus the exact budget uses binomial/tetrahedral counts at the boundary:
  sum_(s=0)^floor(B/2) C(s+d-1,d-1)
       [ n sum_(i<=min(d,B-2s)) C(d,i) - E dim N_projected(order<=B-2s)(α)]
  <= ρ C(B+Δ+d,d).
This is an all-dimensional simplex/cubical interpolation dictionary. For homogeneous linear M, the first theorem bounds generic ρ in terms of the observed mean rank and no logarithmic-size extension is necessary. It does not automatically improve the final general partition-rank constant: the source proof also needs an entropy estimate on the curved zero-family and its full square-zero deformation, which we have not replaced.

## Exact finite checks
- Rank profile frequencies checked by enumeration of every e-by-d matrix in 26 small q,d,e parameter cases (54,159 matrices).
- 96 full simplex Hermite evaluation matrices, q=2,3,5,7, d<=4, B<=min(6,2q-1), coefficient count 2,144, all full rank. The code constructs the ordinary monomial evaluation matrix with first derivative in each named coordinate and eliminates modulo q; no reliance on an asymptotic rank.
```js
function mons(d,B){let out=[];function rec(a,left){if(a.length===d){out.push(a);return}
 for(let j=0;j<=left;j++)rec([...a,j],left-j)}rec([],B);return out}
let mod=(x,p)=>(x%p+p)%p,pow=(x,n,p)=>{let a=1;for(;n;n--)a=a*x%p;return a};
function rank(A,p){
 A=A.map(r=>r.slice());let r=0;
 for(let j=0;j<A[0].length&&r<A.length;j++){
  let i=r;while(i<A.length&&!A[i][j])i++;if(i===A.length)continue;
  [A[r],A[i]]=[A[i],A[r]];let inv=pow(A[r][j],p-2,p);
  for(let k=j;k<A[0].length;k++)A[r][k]=A[r][k]*inv%p;
  for(let i=r+1;i<A.length;i++){let c=A[i][j];if(c)for(let k=j;k<A[0].length;k++)A[i][k]=mod(A[i][k]-c*A[r][k],p)}
  r++;
 }return r;
}
let tests=0,coeff=0;
for(let p of [2,3,5,7])for(let d=1;d<=4;d++)for(let B=0;B<=Math.min(6,2*p-1);B++){
 let L=mons(d,B);if(L.length>300)continue;
 let A=L.map(a=>L.map(b=>{let product=1;
  for(let i=0;i<d;i++){let j=Math.floor(a[i]/2),s=a[i]%2;
   if(s){if(!b[i])return 0;product=mod(product*b[i]*pow(j,b[i]-1,p),p)}
   else product=mod(product*pow(j,b[i],p),p)}
  return product}));
 if(rank(A,p)!==L.length)throw Error([p,d,B]);tests++;coeff+=L.length;
}
console.log({tests,coeff});
```

## Archive mechanisms
- 98da4542, square staircase/forest flows and signed simplex basis: the lower-set Newton index is a direct algebraic realization of the polygonal/simplex transition, and the two-level jet box refines it without extra boundary queries.
- 50094487, sharp second conductor for formal Witt jet probes: finite coefficient precision must distinguish actual mixed jets from their first marginals. Our boundary inequality counts exact physical Hasse masks; it is finite-field, not the Witt-ring lifting conductor.
- 555d7bf6, projective orbit budget for one augmentation rank probe: the projective signature bank attains the generic-to-finite rank bound and now has a complete extension-step rank profile. Littlewood's 27/125 note supplied the full marked vector bank; the new intermediate ranks and simplex interpolation give directions for the next arithmetic tensor geometry session.
