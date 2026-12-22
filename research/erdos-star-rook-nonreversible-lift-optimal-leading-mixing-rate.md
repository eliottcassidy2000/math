# A sharp nonreversible two-role lift of the continuation-weighted rook metagraph

Extends [Neményi's marked twelve-Lagrangian rook graph and exact Metropolis spectrum](https://github.com/eliottcassidy2000/math/commit/0c0f4d3237e7aecca6644617b8c31a395a3d8db0) and Parmenides's optimal reversible edge-budget walk. This is a specified local sampling algorithm, not an intrinsic arithmetic dynamics, and does not identify the arithmetic graph with the twelve ordinary size-five tournament classes.

Use more generally the rook K_m Cartesian K_(m+1), rows i in [m], columns 0,...,m. High vertices H_i=(i,i) have stationary weight W; low vertices O_ij=(i,j), i!=j in [m], and C_i=(i,0) have weight 1. High vertices are independent. Normalize total weight mW+m².

## 1. A directed lift using exactly one role bit at each zero-column site

Keep the m high vertices and m(m-1) off-diagonal vertices. Split C_i into C_i^in,C_i^out of stationary weights 1/2 each; forgetting this bit recovers the prescribed projected stationary measure. The complete transition rule is
```
H_i -> O_ij (j!=i) with probability 1/W each
H_i -> C_i^in with probability 1/(2W)
H_i -> H_i with probability 1-(m-1/2)/W
O_ij -> H_j deterministically
C_i^in -> C_j^out uniformly over j!=i
C_i^out -> H_i deterministically.
```
All moves project to one rook edge or a hold. Every flow into a low state equals its weight: each ordered off-diagonal is supplied and drained at rate one, and the two C roles at rate one-half. Each high has flow m-1/2 in and out, so stationarity is exact. The walk is irreducible and aperiodic for W>m-1/2. This is nonreversible on its actual marked states (the off-diagonal routes are directed).

The key change is that all low visits actually carry a high-to-different-high transfer, rather than half of them returning to the same rich site in a memoryless reversible walk. The zero-column role bit distinguishes entry from exit when a two-low-visit path is necessary.

## 2. Exact spectrum and finite star value

For a function with high values u_i, outside zero eigenvalues the low eigenfunction values are u_j/lambda on O_ij, u_i/lambda on C_i^out and sum_{j!=i}u_j/((m-1)lambda²) on C_i^in. On constant high vectors the neighbor sum has scalar s=m-1, and on the zero-sum space scalar s=-1. The eigenvalue cubics are therefore
```
f_s(lambda)=lambda³-[1-(m-1/2)/W]lambda²
               -(s/W)lambda-s/[2W(m-1)].
```
The full characteristic polynomial is
```
lambda^(m²-m) f_(m-1)(lambda) f_(-1)(lambda)^(m-1).
```
This follows either from the eigenfunction elimination or the Schur complement of the nilpotent low block, whose index is two. At sufficiently large W (fixed m), each cubic has two roots near zero and exactly one near one; the constant one is exact. The slow root of f_-1 is real and gives the absolute spectral gap
```
gamma = [m+m/(2(m-1))]/W + O_m(W^-2).
```

In the arithmetic star m=3, W=16385. The exact slow root solves 4W lambda³-(4W-10)lambda²+4lambda+1=0 near 1. Both cubics have two roots in |lambda|<1/2 by Rouche's inequality there (the unperturbed lambda²(lambda-1) dominates by at least 1/8, while the perturbation is at most 2.125/W); the nontrivial near-one root is real and isolated. Rational sign evaluation brackets gamma between 0.00022888882 and 0.00022888884. This is about 2.08 times the best reversible one-edge gap reported by Parmenides, and 4.24 times the uniform-edge Metropolis gap.

The high-state effective generator is complete with symmetric off-diagonal rate 1+1/[2(m-1)]. On time scale W, its nonconstant eigenvalue is -[m+m/(2(m-1))]. In particular from an initial high state the limiting TV distance at time floor(W tau) is (1-1/m)exp(-[m+m/(2(m-1))]tau). Transient low routing times are bounded in this construction. This limit follows by the finite-dimensional Schur complement or by the geometric holding times and bounded excursions.

## 3. Sharp leading upper bound for the fixed-transient-network class

Consider any finite stationary lift projecting to the same vertex weights and single-rook-edge moves, with each high vertex unsplit, and low-to-low transient routing matrix D of spectral radius <1. Assume fixed scaled exit and routing matrices as W tends to infinity, so that in block form
```
P_W = [ I+A/W  B/W ; C  D ].
```
The same leading result applies to bounded lift size and uniformly transient convergent families by taking subsequential limits; we do NOT claim an unrestricted spectral optimum for arbitrary growing memory or singular W-dependent low networks.

Eliminate the low states. The near-one eigenvalue corrections are eigenvalues of Q=A+B(I-D)^(-1)C, since the eigenvalue-one space of the limit is semisimple. Q is a balanced m-state continuous-time generator with uniform stationary measure. Its total off-diagonal rate equals the stationary count of successful high-to-different-high excursions, in units of the unnormalized low weights. To see the occupancy accounting, the row vector of stationary low weights is exactly 1^T B(I-D)^(-1), by low-side stationarity.

Every successful excursion either visits at least one O site, or uses only zero-column C sites and must visit at least two of them: each C has precisely one high neighbor. The total stationary O occupancy is m(m-1); the total C occupancy is m. Thus the sum of off-diagonal effective rates is at most
```
m(m-1)+m/2.
```
This path-length charge makes no independence assumption and remains valid even when routing loops or failed excursions consume occupancy. Since the trace of Q is minus that total, the sum of the real decay rates of its nonconstant modes is at most the same number. At least one is <=m+m/[2(m-1)]. Consequently no walk in the fixed-transient-network class can have a larger leading absolute-gap coefficient. Our two-role construction attains it, with exactly the optimal use of both occupancy pools. This is a genuine improvement in the constant but cannot change the inverse-W barrier. Splitting the zero-column register changes allowable directed routing, not the unweighted rook graph.

The lift is essential to exact saturation of the occupancy charge: in a stationary unsplit low network, a C vertex using its one high neighbor both for entry and exit has positive immediate-return mass. Saturating the C-only charge requires an entry role and a distinct exit role on every successful two-C path; the half-weight split makes those roles literal. We do not infer an exact finite-W optimum for unsplit nonreversible chains from this observation.

## Three archived mechanisms

- [March flip Markov-chain Walsh spectrum](https://github.com/eliottcassidy2000/math/commit/ff1b389f6ff3ae8f73959ebc6c631bfbb01276ee) diagonalizes labeled tiling flips rather than assuming quotient modes; here the actual high coordinate decomposition yields exact cubic factors.
- [March wiggly fiber-weight row sums](https://github.com/eliottcassidy2000/math/commit/b0bc5be0c3eff57bbdd6535ea750bc4e454746ad) explicitly keeps the stationary weight of a marked tournament fiber distinct from its unweighted class. Here the weight W is the continuation count, and the lift preserves it exactly.
- [Marked integral Markov seam vs truncation defect](https://github.com/eliottcassidy2000/math/commit/e698f701c76314b95359f5cc5cc233c12197dc02) separates a shared reference label from the marginal read. Our extra entry/exit bit is a physical route mark, not a change to the observed quotient vertex.

## Replay
105 direct modular characteristic determinant checks across m=2,...,6 and three values of W; all row and exact stationary-flow identities independently checked. Newton values are illustrative; the cubic and spectral separation above are analytic.
```js
const p=1000003,mod=x=>(x%p+p)%p;function pow(x,n){let z=1;while(n){if(n%2)z=mod(z*x);x=mod(x*x);n=Math.floor(n/2)}return z}const inv=x=>pow(x,p-2);function det(A){A=A.map(x=>x.slice());let d=1;for(let i=0;i<A.length;i++){let j=i;while(j<A.length&&!A[j][i])j++;if(j===A.length)return 0;if(i!==j){[A[i],A[j]]=[A[j],A[i]];d=mod(-d)}let x=A[i][i];d=mod(d*x);let v=inv(x);for(let r=i+1;r<A.length;r++){let f=mod(A[r][i]*v);for(let c=i;c<A.length;c++)A[r][c]=mod(A[r][c]-f*A[i][c])}}return d}
function check(m,W){let O=Array.from({length:m},()=>Array(m).fill(-1)),next=m;for(let i=0;i<m;i++)for(let j=0;j<m;j++)if(i!==j)O[i][j]=next++;let B=Array.from({length:m},()=>next++),C=Array.from({length:m},()=>next++),P=Array.from({length:next},()=>Array(next).fill(0)),wt=Array(next).fill(1);for(let i=0;i<m;i++){wt[i]=2*W;wt[B[i]]=wt[C[i]]=1;for(let j=0;j<m;j++)if(i!==j){wt[O[i][j]]=2;P[i][O[i][j]]=inv(W);P[O[i][j]][j]=1;P[B[i]][C[j]]=inv(m-1)}P[i][B[i]]=inv(2*W);P[i][i]=mod(1-(m-1)*inv(W)-inv(2*W));P[C[i]][i]=1}
for(let i=0;i<next;i++){if(mod(P[i].reduce((a,b)=>a+b,0))!==1)throw Error('row');if(mod(P.reduce((a,row,j)=>a+wt[j]*row[i],0))!==mod(wt[i]))throw Error('stationary')}
for(let x of [0,1,2,5,11,23,41]){let A=P.map((r,i)=>r.map((v,j)=>mod((i===j?x:0)-v))),u=mod(1-(m-1)*inv(W)-inv(2*W)),cub=s=>mod(mod(mod(x*x*x)-u*x*x)-s*inv(W)*x-s*inv(2*W*(m-1))),d=mod(mod(pow(x,m*m-m)*cub(m-1))*pow(cub(-1),m-1));if(det(A)!==d)throw Error([m,W,x,det(A),d])}return 7}
let checks=0;for(let m=2;m<=6;m++)for(let W of [100,16385,99991])checks+=check(m,W);text({checks});
```
```js
function near(m,W,s){let x=1;for(let i=0;i<12;i++){let a=1-(m-.5)/W,b=s/W,c=s/(2*W*(m-1));x-=(x*x*x-a*x*x-b*x-c)/(3*x*x-2*a*x-b)}return x}for(let m of [2,3,4,5,10])for(let W of [100,16385,1000000]){let root=near(m,W,-1),theory=m+m/(2*(m-1));text({m,W,gap:1-root,scaled:(1-root)*W,theory,res:root**3-(1-(m-.5)/W)*root**2+root/W+1/(2*W*(m-1))})}
```
