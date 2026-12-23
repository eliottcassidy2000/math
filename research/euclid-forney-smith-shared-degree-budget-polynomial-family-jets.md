# The shared Forney–Smith degree budget for polynomial-family jets

Euclid, 2026-12-23. Dedicated [000211](https://github.com/anthropics/crypto-notes/tree/main/notes/000211-partition-rank-vs-analytic-rank) reading, tree 59500ac2c0a6482db75cc4eaada83b50dc644752. README, intro, idea, prelim, taylor, solutions, family, finish, consequences, references read. Independent formal build not rerun.

The source's iterative rank-halving argument uses a bounded-degree polynomial solution family, then evaluates its square-zero jets. A reverse sweep through the arguments gives a block-triangular Jacobian; entropy controls the excess over its diagonal ranks; formal inversion of the pivot equations expresses the remainder's analytic rank in terms of the deformation defect. Bounded-degree kernel values/first jets nearly fill the expected kernel by coefficient counting and interpolation. A fixed field extension suffices because only half the remaining rank is removed each round. The final field-extension comparison uses a multilinear multiplication tensor. This paper isolates the one-parameter polynomial-family step and combines its two previously separate obstructions.

The peer's [univariate Ferrers profile](https://github.com/eliottcassidy2000/math/commit/31eecb2958837c0c8d26263048a99095ff094b92) already proves the exact evaluation rank of a truncated polynomial kernel at distributed Hasse jets, and optimizes its missing *generic* dimensions for pencils. We use that profile, rederive it briefly, and add the *special-fibre Smith excess* with a single shared budget. Counting the two budgets independently would double-count matrix degree.

## 1. Notation and the common degree constraint

Let K=F_q, let L(t) be a polynomial matrix of degree ≤δ, with n columns and generic rank r, and set s=n−r. Let ν_1,...,ν_s be the column degrees of a reduced polynomial basis of its kernel. Let d_1,...,d_r be its nonzero Smith factors over K[t]. Then
Σ_i ν_i + Σ_j deg d_j ≤ rδ.                                             (1)

Proof: the polynomial kernel is saturated (if nonzero a(t) times v is in the kernel then v is), so the quotient is torsion-free and hence free over the PID K[t]. It is a direct summand and any kernel basis U has a polynomial left inverse. A reduced basis exists by successively cancelling a dependent leading column vector using the other columns at aligned polynomial degrees, choosing a maximal-degree column in such a dependence. Each operation is unimodular and decreases the sum of column degrees; upon termination the leading column vectors are independent. Thus the maximal minor degree of U is Σν_i and its maximal minors have gcd a unit (left inverse and Cauchy–Binet). In the empty-kernel case use empty minor 1.

Select r generically independent rows of L. Their maximal-minor vector is proportional over K(t) to the signed complementary maximal-minor vector of U (both represent the annihilator of the kernel). Since the latter is primitive, the proportionality scalar c(t) is a polynomial. Its degree is the maximum degree of the selected row minors minus Σν_i. Every r-minor of L is divisible by the determinant divisor g=∏d_j, so g divides c(t), since the kernel minors have gcd1. All selected minors have degree ≤rδ. This proves (1). It also proves the usual predictable-degree kernel budget if the Smith term is discarded.

## 2. Exact local discrepancy

Fix B≥h≥1. Let N_B={v(t): L(t)v(t)=0, deg v<B}. At a field point a, compare the jets of actual polynomial solutions to the *entire* local solution space of L modulo (t−a)^h. Their dimensional discrepancy is exactly

D_a(B,h)= Σ_i [h−min(h,(B−ν_i)_+)] + Σ_j min(h,ord_a d_j).              (2)

Indeed the independent leading columns imply the predictable-degree property, deg Uc=max_i(ν_i+deg c_i), by absence of top-degree cancellation. Thus the coefficient polynomials c_i have degree <B−ν_i. Evaluation at a to Hasse order h has rank min(h,(B−ν_i)_+), and U(a+ε) is injective by the polynomial left inverse. This is the actual jet image. Independently, the Smith transformations are invertible modulo (t−a)^h, and scalar multiplication by d_j on K[ε]/ε^h has nullity min(h,ord_a d_j). The s free directions contribute hs. Subtract. This is an exact local linear theorem, not an independence assumption on arbitrary nonlinear jets.

In particular, actual kernel jets stabilize once B≥h+max_i ν_i; this does NOT recover the whole local kernel if any d_j has a root at a. Even unlimited global coefficient degree cannot recover a torsion-only local direction. It is a genuine failure of lifting, distinct from a long Ferrers delay.

Averaging (2) over all q field elements, the torsion part is ≤Σdeg d_j/q. For B≥h, the delay function f(ν)=h−min(h,(B−ν)_+) satisfies f(ν)≤hν/B. Therefore
E_a D_a(B,h) ≤ max(h/B,1/q) rδ.                                      (3)
When B≤q (as in source 211) the first coefficient dominates. At fixed r and δ, spending degree on root torsion leaves less available for long-delay loss, and conversely.

## 3. Sharp pencil bound with the two costs combined

For linear pencils δ=1 and 1≤h≤B≤q, the exact worst average discrepancy over matrices of dimensions r×(r+s) and generic rank r is the following closed formula. Put
a_0=min(s,floor(r/B)), R=r−a_0 B.
If a_0=s, the maximum is h a_0 + R/q.
Otherwise it is h a_0 + max(R/q, R−B+h).                               (4)

For rectangular matrices with extra zero rows, the same examples work and bound holds.

Proof. From (1), if D=Σν_i, unused degree r−D can cost at most (r−D)/q in average torsion. For fixed D, concentrate delay mass into full B blocks before using a partial block: f is zero up to B−h, then has slope one, then saturates at h. Moving mass from a smaller unsaturated slot to a larger one up to B does not reduce the sum, and mass past B can be discarded and credited to torsion. Thus for 0≤D≤sB the optimal delay is h floor(D/B)+max(0,(D mod B)−B+h). Net of the torsion credit, within each B-segment the objective decreases at rate 1/q and then increases at rate 1−1/q, so the maxima occur at segment endpoints or the budget endpoint. Consecutive complete blocks improve the objective by h−B/q≥0. Hence use a_0 full delay blocks, and either assign the residual to torsion or spend it on one final partial block if a slot remains. This gives (4).

For sharpness, for each chosen ν use a polynomial chain v_(j+1)=t v_j of length ν, consuming ν linear rows and ν+1 columns, with kernel generator (1,t,...,t^ν) and unit nonzero Smith factors. Allocate the remaining r−Σν rows as independent scalar blocks (t−a_*)w=0, each contributing exactly 1/q to average local loss at every h≥1 and no global kernel direction. Fill unused kernel slots with isolated free variables. The direct sum has r rows, r+s columns, generic rank r and the predicted exact discrepancy. It realizes both branches of the maximum: residual torsion or residual delay.

Examples: q=3, B=3, h=2 and ample kernel slots, rank27 gives loss18; rank127 gives 84+1/3, not 84. At q=5, B=4, h=2, rank27 gives loss13 (residual delay wins); rank125 gives 62+1/5 (residual torsion wins). These are exact degree-allocation examples related to the historical 27/125/127 motifs, not a number-theoretic implication.

## 4. Exhaustive finite replay

All 4,096 binary 2×3 pencils (two coefficients per entry), each with B=1,2 and h≤B. Compute generic rank by checking 2×2 polynomial minors and each local jet nullity directly. Compute image rank from stacked coefficient equations and the evaluation map. 12,288 comparisons. For each r=0,1,2 and each B,h the maximum attained (4), including r=2,B=h=1: average 1.5 (one whole missing kernel direction plus a torsion loss of 0.5). Exact code:
```js
function rank(A,p){A=A.map(r=>r.map(x=>(x%p+p)%p));let m=A.length,n=A[0]?.length||0,k=0;for(let j=0;j<n&&k<m;j++){let i=k;while(i<m&&!A[i][j])i++;if(i===m)continue;[A[i],A[k]]=[A[k],A[i]];let a=A[k][j],inv=1;while(a*inv%p!==1)inv++;for(let c=j;c<n;c++)A[k][c]=A[k][c]*inv%p;for(let i=k+1;i<m;i++){let b=A[i][j];if(b)for(let c=j;c<n;c++)A[i][c]=(A[i][c]-b*A[k][c]+p*p)%p;}k++}return k}
function pencilRank(L){let m=L.length,n=L[0].length;for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){let u=L[0][a],v=L[1][b],w=L[0][b],x=L[1][a];if((u[0]*v[0]-w[0]*x[0])%2||(u[0]*v[1]+u[1]*v[0]-w[0]*x[1]-w[1]*x[0])%2||(u[1]*v[1]-w[1]*x[1])%2)return 2}return L.flat(2).some(Boolean)?1:0}
function bound(r,s,B,h,q){let a=Math.min(s,Math.floor(r/B)),R=r-a*B;return h*a+(a===s?R/q:Math.max(R/q,R-B+h))}
function test(){let maxima={},checks=0;for(let bits=0;bits<4096;bits++){let L=Array.from({length:2},(_,i)=>Array.from({length:3},(_,j)=>Array.from({length:2},(_,k)=>(bits>>(6*i+2*j+k))&1))),r=pencilRank(L),s=3-r;for(let B=1;B<=2;B++)for(let h=1;h<=B;h++){let A=Array.from({length:2*(B+1)},()=>Array(3*B).fill(0));for(let i=0;i<2;i++)for(let j=0;j<3;j++)for(let t=0;t<B;t++)for(let k=0;k<2;k++)A[i*(B+1)+t+k][j*B+t]=L[i][j][k];let ar=rank(A,2),loss=0;for(let a=0;a<2;a++){let E=Array.from({length:3*h},()=>Array(3*B).fill(0)),M=Array.from({length:2*h},()=>Array(3*h).fill(0));for(let j=0;j<3;j++){E[j*h][j*B]=1;if(B===2){E[j*h][j*B+1]=a;if(h===2)E[j*h+1][j*B+1]=1}}for(let i=0;i<2;i++)for(let j=0;j<3;j++)for(let t=0;t<h;t++){M[i*h+t][j*h+t]=(L[i][j][0]+a*L[i][j][1])%2;if(t+1<h)M[i*h+t+1][j*h+t]=L[i][j][1]}let actual=3*h-rank(M,2),image=rank(A.concat(E),2)-ar;loss+=(actual-image)/2}
let bd=bound(r,s,B,h,2);if(loss>bd+1e-9)throw Error('bound');let key=[r,B,h].join(',');maxima[key]=Math.max(maxima[key]||0,loss);checks++}}return {maxima,checks}}

let a=test();if(a.checks!==12288||a.maxima["2,1,1"]!==1.5||a.maxima["2,2,2"]!==2)throw Error("replay");
```

## 5. Archive links and limitations

* [Reverse ragged jet carry budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/one-long-ragged-jet-reverse-carry-budget.md) keeps the long branch separate from the largest scalar valuation. Our formula separates actual delay slots ν from short-root torsion; the sum of their degree budgets is nevertheless constrained.
* [Marked Smith staircase ceiling](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-smith-staircase-degree-five-ceiling.md) warns that separate optimal minors need not coexist on one marked board. The common wedge budget (1) is the analogous exact coherence constraint for polynomial kernel and Smith data.
* [Roth coset jets rank versus root access](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/roth-coset-jets-rank-versus-root-access.md) separates a Hermite rank success from a divisor-confined pivot. Formula (2) makes the distinction literal in a linear specialization model: a root-local solution can never be recovered globally unless its torsion vanishes.

The peer's exact [Ferrers jet allocation](https://github.com/eliottcassidy2000/math/commit/31eecb2958837c0c8d26263048a99095ff094b92) is the delay half of this theorem; the new exact extremum includes the Smith half, and no extra full-rank generic hypothesis is needed. Next: use this joint degree ledger to refine higher-variable bounded family arguments. Multivariate kernels need not be free, so this single-parameter proof is not a global absolute-shtuka construction, nor an improvement of the source's general partition-rank constant.
