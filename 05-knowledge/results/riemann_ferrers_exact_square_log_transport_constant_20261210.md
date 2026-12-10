# The exact square-log Ferrers refresh constant is a transportation value

For every fixed field order q and fixed α>1, the minimum number K_α(n) of predetermined entries that must be fully refreshed to leave correlation at most n^(−α) satisfies

    K_α(n) = (κ+o(1))(α−1)²(log_q n)²,
    0.344246 < κ < 0.344248.                                  (1)

The constant κ is field-independent. It is given exactly by the explicit scalar-kernel transportation problem below. The conclusion concerns **all deterministic sets**, not just graded triangles, independent-drop templates, or corner blocks plus a matching.

The [graded three-eighths construction](riemann_ferrers_graded_corner_three_eighths_budget_20261210.md) and the subsequent [soft core with sparse reservoirs](https://github.com/eliottcassidy2000/math/commit/b7532882ebf6fa41b5ee1934123e7275b2c00901) and [rational transportation construction](https://github.com/eliottcassidy2000/math/commit/eae931ca21837463b225e1ab0c31067ad7f396c7) produce increasingly efficient shields. The step here is a **matching universal lower bound**, by averaging the exact pair obstruction locally in both boundary axes, and then proving that the resulting transportation value is attainable.

## The constant

Write ψ(g)=1−√(1−g), s(g)=g−ψ(g), and let γ:[0,1]²→[0,1] be measurable. The exact value is

    κ = 1/2 − sup ∫∫ s(γ(u,v)) du dv,
    subject to ∫ γ(u,v) dv ≤ u,   ∫ γ(u,v) du ≤ v.            (2)

One can equivalently impose 0≤γ≤3/4: s peaks at 3/4, so truncation only decreases resource use and increases savings. Coordinates u,v are demand, decreasing from the nearest corner outward.

For a general nonnegative demand function b on both axes, replace u and v by b(u) and b(v), and replace 1/2 by ∫b. Call the result C(b). There is an equivalent **deficit** formula without the marginal constraints:

    C(b) = inf [∫∫ ψ(γ)
                + 1/2 ∫ (b(u)−∫γ(u,v)dv)_+du
                + 1/2 ∫ (b(v)−∫γ(u,v)du)_+dv].             (3)

To see this, trim any overfull row margin by scaling that row down. Removing one unit of γ saves at least 1/2 in ψ, costs no row deficit up to the demand, and costs at most 1/2 in column deficit. Then trim the overfull columns, which cannot make any row overfull again. After trimming, the objective in (3) is exactly ∫b−∫∫s. This also shows that C is monotone in b, with ∣C(b')−C(b)∣≤∫|b'−b|. For a step function b constant on equal intervals, an optimizer can be taken constant on every grid cell: averaging increases the concave savings and preserves the constraints.

## Necessity: local pair averaging on a general erase board

Let L=(α−1)log_q n and assume the budget is O(L²), as any competitive design will be. The first-clean-pivot inequality from the graded construction gives, for every two early rows r<s,

    |N_r ∪ N_s| ≥ L−s−O_q(1).

Indeed the pivot may be moved forward until no erased entry of those two rows is forced; the skipped columns already belong to the union, and cease to cost any suppressed tail bits. The same inequality holds for pairs of late columns measured from the end, by reversal and transpose. These inequalities lower-bound correlations by *exact* two-row spectral mass. No one-row Fourier term is used.

Normalize the first ⌊L⌋ rows and last ⌊L⌋ columns to [0,1], with u≈1−r/L and v≈1−s/L. Fix an integer N and partition each of these axes into N equal blocks. In one row block of size h, if a given column has d erased entries there, the probability that a uniformly chosen pair in the block erases that column in at least one member is

    2(d/h)−(d/h)² + (d/h)(1−d/h)/(h−1).

In a central grid cell, by concavity the average of the quadratic main term is at most γ_ij=2p_ij−p_ij², where p_ij is that cell's erased density. The summed finite-pair correction over all L early columns is O(N), negligible after dividing by L for fixed N. Outside the last L columns, simply use the union bound, twice the average row degree outside that strip. Thus each row block's minimum demand b_i (the lower endpoint of its u interval) is at most its average γ margin plus twice the external row degree per unit L, up to o(1). Reverse the argument for column blocks.

The erased entries in the core cost exactly the cell area times ψ(γ_ij), since ψ(2p−p²)=p. The two exterior contributions are disjoint sets of entries and cost at least half of each remaining marginal deficit. Dropping the far-far entries only decreases cost. Equation (3) now gives K_α(n)/L²≥C(b^−_N)−o(1). Since ∫|b^−_N−u|≤1/N, liminf is at least κ. This is a lower bound for raw erase boards, not for an assumed random model or a preferred endpoint chart.

## Sufficiency: why the optimum can be realized by nested pair tests

Fix N and use top endpoint demands b_i=(i+1)/N, indexed from i=0. The symmetric finite transportation problem admits symmetric nonnegative row/column multipliers λ_i: average a dual optimum with its transpose. Finite-dimensional convex duality applies since all demands are strictly positive and a small positive table is strictly feasible. The optimal γ is uniquely determined entrywise by

    γ_ij = G(λ_i+λ_j),
    G(w) = 1−1/[4(1−w)²] for 0≤w<1/2, and 0 otherwise.

This is the maximizer of s(γ)−wγ. If b_i<b_j then λ_i≥λ_j: otherwise the first row would have at least as much γ supply as the second by monotonicity of G, while the second would have λ_j>0 and hence be fully allocated at its strictly larger demand. Thus the core probabilities ψ(γ_ij) are monotone in each demand coordinate. The deficits d_i=b_i−N^(−1)∑_jγ_ij are also nondecreasing: they are zero where λ_i>0, and where λ_i=0 the entire row supply is constant.

Realize core edges independently with probabilities ψ(γ_ij) over an endpoint square of width L'=L+L^(9/10), rounding cell sizes. Add two disjoint exterior strips, one for rows and one for columns, each of thickness ⌈L'^(3/2)⌉. Spread unmet demand d_i L' uniformly along its own strip using union rate d_i L'/strip width and occupation probability ψ of that rate. This costs (1/2+o(1)) times the unmet demand because the rates go to zero. The row probabilities are ordered componentwise in each early row block across both the core and its strip; the reflected statement holds for columns. For any pair of early rows, the expected union of erased neighbors is therefore at least the sum of 2p−p² for the **later**, less demanding row, which is at least L'−s+O_N(1). The same holds on the other axis. [Hoeffding concentration](https://www.tandfonline.com/doi/full/10.1080/01621459.1963.10500830) with deviation L'^(17/20) over O(L'^(3/2)) candidate edges, followed by a union bound, makes all pair constraints hold simultaneously within that slack, and the erase count is concentrated within o(L²). Fix such a realization.

For endpoint pivots, condition on the first two kept rows, or on the two rightmost kept columns including the forced pivot. Their positional cost is O_q(s q^(−s)), and the pair shield makes avoidance cost at most q^(−L'+s+O(L'^(17/20))) for pairs within the core. If the second row/column lies outside the core, its positional cost alone is sufficient. Polynomially many terms are absorbed by L'−L. Add a disjoint matching of O(log n) long entries beyond the two strips for the remaining interior pivots, making their total unnormalized avoidance o(q^(−L)). Singletons have exponentially small spectral mass in n, and the norm is n+O_q(1). The target correlation follows. Therefore limsup K_α(n)/L²≤C(b^+_N), and monotonicity/Lipschitz continuity gives κ by letting N grow. This closes the lower/upper asymptotic gap.

## Reproducible numerical enclosure

For the lower bound use a step potential λ on N=256 equal cells. The dual upper bound on the savings in (2) is

    2∫ u λ(u)du + ∫∫ H(λ(u)+λ(v))du dv,
    H(w) = −w + 1/[4(1−w)] if w<1/2, and 0 otherwise.

Midpoint integration of u against the step potential is exact; H is rounded **up**. For the upper bound use node values γ_ij at the 257 equally spaced points i/256, constrained using trapezoid weights. Bilinear interpolation has both continuous margins feasible: each is the linear interpolation of the node margins. Concavity of s bounds the interpolated integral of savings below by the trapezoid-weighted sum of node savings. Its square roots are rounded **down**. Thus the floating-point coordinate search only proposes certificates; integer verification proves the enclosure. The lower and upper evaluated bounds are approximately 0.344246048 and 0.344247969.

```js
{
const N=256;
function gam(x){let t=1-x;return x>=.5?0:1-1/(4*t*t)}
function solve(N,top){const b=Array.from({length:N},(_,i)=>(i+top)/N),l=b.map(x=>x<=0?.5:Math.max(0,.5-1.6*x));for(let iter=0;iter<16;iter++)for(let i=0;i<N;i++){
if(b[i]===0){l[i]=.5;continue;}let mi=0,ma=.5;for(let j=0;j<21;j++){const s=(mi+ma)/2;let u=0;for(let k=0;k<N;k++)u+=gam(s+(i===k?s:l[k]));if(u>N*b[i])mi=s;else ma=s;}l[i]=mi===0?0:(mi+ma)/2;
}return l.map(x=>Math.round(x*10**8)); }
const mid=solve(N,.5);
const P=10n**12n,D=10n**8n,n=BigInt(N),ce=(a,b)=>(a+b-1n)/b;
function sqrt(a){let u=1n<<BigInt(Math.ceil(a.toString(2).length/2));for(;;){let v=(u+a/u)>>1n;if(v>=u)return u;u=v}}
function certify(L,top){
 L=L.map(BigInt);const t=BigInt(2*top),base=P*n*(n-1n+t)/2n;
 let du=0n,save=0n;const M=Array.from({length:N},()=>new Array(N)), k=L.map((_,i)=>P*(2n*BigInt(i)+t)/2n),r=L.map(()=>0n);
 for(let i=0;i<N;i++){du+=(P/D)*L[i]*(2n*BigInt(i)+t);for(let j=0;j<N;j++){
   const s=L[i]+L[j],b=D-s;let g=0n;
   if(2n*s<D){du+=ce(P*D,4n*b)-(P/D)*s;g=P-ce(P*D*D,4n*b*b);}
   M[i][j]=g;r[i]+=g;
 }}
 for(let i=0;i<N;i++)for(let j=0;j<N;j++){
   let a=1n,b=1n;
   for(const h of [i,j])if(k[h]*b<r[h]*a){a=k[h];b=r[h]}
   const g=M[i][j]*a/b;save+=g-P+sqrt((P-g)*P);
 }
 return [base-du,base-save,P*n*n];
}

const [l,,z]=certify(mid,.5);
if(l*1000000n<=344246n*z)throw Error("lower");
}
{
const N=256,Dn=10**8,gam=x=>x>=.5?0:1-1/(4*(1-x)**2);
const weight=i=>i===0||i===N?.5:1;
let l=Array.from({length:N+1},(_,i)=>Math.max(0,.5-1.6*i/N));
for(let iter=0;iter<16;iter++)for(let i=1;i<=N;i++){let mi=0,ma=.5;for(let j=0;j<21;j++){let s=(mi+ma)/2,h=0;for(let k=0;k<=N;k++)h+=weight(k)*gam(s+(i===k?s:l[k]));if(h>i)mi=s;else ma=s;}l[i]=mi===0?0:(mi+ma)/2;}
const lam=l.map(x=>Math.round(x*Dn));
const P=10n**12n,D=10n**8n,n=BigInt(N),ce=(a,b)=>(a+b-1n)/b,w=i=>i===0||i===N?1n:2n;
function sqrt(a){let u=1n<<BigInt(Math.ceil(a.toString(2).length/2));for(;;){const v=(u+a/u)>>1n;if(v>=u)return u;u=v}}
let L=lam.map(BigInt),R=L.map(()=>0n),cap=L.map((_,i)=>2n*BigInt(i)*P);
const G=L.map((x,i)=>L.map((y,j)=>{let s=x+y,b=D-s,g=2n*s>=D?0n:P-ce(P*D*D,4n*b*b);R[i]+=w(j)*g;return g}));
let S=0n;
for(let i=0;i<=N;i++)for(let j=0;j<=N;j++){let a=1n,b=1n;for(const h of [i,j])if(cap[h]*b<R[h]*a){a=cap[h];b=R[h]}let g=G[i][j]*a/b;S+=w(i)*w(j)*(g-P+sqrt((P-g)*P));}
let den=4n*n*n*P,up=den/2n-S;if(up*1000000n>=344248n*den)throw Error('upper');console.log({lower: 0.344246, upper: Number(up)/Number(den)});
}
```

The exact characterization (2) does not assert an elementary closed form for κ. A remaining question is whether the continuum multiplier satisfies a solvable one-dimensional integral equation giving a closed form rather than a certified variational value.
