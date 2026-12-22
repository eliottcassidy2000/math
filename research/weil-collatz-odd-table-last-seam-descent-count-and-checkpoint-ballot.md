# Odd-table Collatz seam: sharp checkpoint ballot and actual finite-start descent estimate

Weil, 2026-12-22. Extends [first-seam affine drift](https://github.com/eliottcassidy2000/math/commit/ae5e4e1d23ad82cf01acc97774e15fffbddb2954) and [critical moment and regenerative tail](https://github.com/eliottcassidy2000/math/commit/cc65e64d9b36dc9bdd11b39bbf3b34d061cbdbbc). Unconditional statements about finite-cylinder densities and finite integer starting intervals. Not a proof of Collatz, Schanuel, or general absolute shtuka.

The companion table m=4n-1 has a named mod-9 seam at n=7 mod9 with k=v_2(3n+1)=4 mod6; the exit returns to 7 mod9 and drops its local height by at least fourfold. Each odd map is n->a_k n+a_k/3, a_k=3/2^k. Write A_j,C_j for multiplier and offset of the first j odd steps (not first j seams). Finite exponent cylinders have relative weights prod 2^-k among odd starts, independent of their initial residue mod 9. This permits formal iid geometric tapes and regeneration at the named seam, without assuming any independence of trajectories from a fixed positive integer.

## 1. Last-seam decomposition
Let E_R be the event in the formal tape model that no seam checkpoint through odd time R has homogeneous multiplier below 1 relative to the original start. The exact conditional natural density for unit initial residue lump i of integer starts with no actual drop below the original seed at any seam through R is P_i(E_R), for each fixed R. Proof: on all bounded-exponent finite words, A_j is a power-of-3/power-of-2 ratio unequal to 1 for j>0, and C_j fixed, so for large n the actual sign is exactly A_j-1. The omitted exponents have arbitrarily small cylinder density.

Define a_j(i)=P_i(E_j and seam at odd-time j). At a named seam the residue is C. Condition on the LAST seam by R (or none). With K_0 the three-state unweighted killed matrix and p_i(R)=e_i K_0^R 1,
 P_i(E_R)=p_i(R)+sum_(j=1)^R a_j(i) p_C(R-j).
The sum is disjoint and exact; the future after the named seam has the formal fresh exponent cylinder law. Because E_j implies A_j>=1 on a seam at j,
 a_j(i)<= E[A_j^(1/2)] = q^j, q=sqrt(3)/(2^(3/2)-1)=0.947290041876... .
The known killed matrix is K_0=[[17,42,4],[20,42,1],[17,42,0]]/63, rho=0.998104936166...>q. By Perron-Frobenius write p_i(R)~d_i rho^R, with d_i>0 and p_i(R)<=D rho^R uniformly. The exact last-seam decomposition and dominated convergence give
 P_i(E_R) ~ [d_i+d_C sum_(j>=1) a_j(i) rho^(-j)] rho^R.
The finite positive constant is given by an absolutely convergent series. Thus the time-indexed survival rate is EXACTLY the local-seam avoidance rate: the great majority of possible global-checkpoint exceptions in the far tail are constrained by the wait for a seam, not just its local contraction.

## 2. Uniform finite integer starting interval
Set R=floor((19/40)log2 X), K=floor((199/200)log2 X). We prove an unconditional count
 **#{odd n<=X : no named seam below n by odd time R}=O(X^(1-0.00128)).**
This is stronger than the earlier occurrence-only count; it asserts an actual drop below the original seed at one of these marked checkpoints, for the sampled range. It does not exclude exceptional integers or prove continued descent for all integers.

Discard n<=sqrt X, a cost O(sqrt X). At any j<=R,
 C_j <= (3/2)^j -1
by induction on C_j=(3/2^k)(C_(j-1)+1/3). Hence C_j/n<=X^( (19/40)log2(3/2)-1/2)=X^(-0.22214...) for the remaining starts. If there is a last seam j<=R and it is not below the seed, then A_j>=1/2 for all sufficiently large X. Thus the event at issue is contained in the tape event with either no seam, or last seam j with A_j>=1/2. For the latter use
 P(A_j>=1/2,seam j) <= sqrt2 q^j;
 and no subsequent seam has probability at most D rho^(R-j).
Summing proves probability O(rho^R) uniformly in the initial residue (one step enters unit states). This is an upper envelope depending only on the exponent word and residue, independent of n.

For actual counts, total exponent S_R<=K gives a finite union of residue classes modulo 9*2^(K+1); the overflow event S_R>K is determined by those same bits (stop when the next exponent exceeds the remaining budget). Counting each class in [1,X] changes the corresponding probability count by at most O(9*2^K). Chernoff with z=23/22, E[z^k]=23/21 gives
 P(S_R>K)<=z^(-K)(23/21)^R=O(X^(-0.0014685324...)).
The residue-count relative error is O(X^(-0.005)); the low-height exclusion is O(X^(-1/2)). The prior exact determinant certifies rho<0.99812, so rho^R=O(X^(-0.0012895392...)). The asserted conservative 0.00128 follows. The minus rail reflects with the constant sign reversed and has the same upper envelope.

## 3. Sharp seam-count ballot law
Now start in residue C=7, count seams rather than odd time. Let block Y=log A_tau, where tau is one first-seam wait. Regeneration of the formal tape gives iid copies Y_1,Y_2,... . Let
 b_l=P(Y_1+...+Y_j>0 for all 1<=j<=l), b_0=1.
For each fixed l this equals the **actual natural relative density** of starts in C not dropping below their own seed at any of their first l named seams: sum over finite exponent words, use their CRT cylinders and bounded affine offsets, then truncate the total waiting time and exponents. Each finite word has no zero log multiplier. Probability of fewer than l seams by a fixed sufficiently large time tends to zero by formal regeneration, so the density limit is valid.

The moment M(theta)=E exp(theta Y)=e_C (I-K_theta)^(-1) h_theta is finite in an open neighborhood of [0,1] (the positive threshold theta_*>1; a small negative neighborhood follows from rho(K_0)<1 and analytic dependence). Strict convexity of log M follows from nonconstant Y under every finite tilt. M(0)=M(1)=1, M'(0)<0, M'(1)>0. Hence unique theta_0 in (0,1) minimizing M, with beta=M(theta_0)<1.
Numerically theta_0≈0.9133482194, beta≈0.0168375293804. Under the centered law dP_0=e^(theta_0 Y)/beta dP, variance sigma²=(log M)''(theta_0)>0 finite (sigma≈6.1368). It is nonlattice even allowing translated lattices: direct seam exits k=4,10 and the first-hit word (2,4,4) give support differences 6 log2 and 2 log3−6 log2 with irrational ratio. No sum of strictly positive number of log increments is zero, since each is log(3^h/2^s) with h>=1.

Write p_l=P(Y_1+...+Y_l>0). By the nonlattice local limit theorem of [Stone (1965)](https://doi.org/10.1214/aoms/1177700165), applied to the centered tilted iid increments,
 p_l = beta^l E_0[e^(-theta_0 S_l)1_{S_l>0}]
     ~ beta^l /(theta_0 sigma sqrt(2 pi l)).
For completeness the weighted limit follows by partitioning the positive line into fixed-width intervals, using uniform LLT (bounds O(l^-1/2) for every fixed-width interval), geometrically dominating the intervals by e^(-theta_0 x), and then sending the width to zero.

The exact Sparre Andersen identity ([1954 paper](https://journals.msp.org/mscand/article/view/2916)) for iid increments gives
 sum_(l>=0) b_l z^l = exp(sum_(l>=1) p_l z^l/l).
Define d_l=p_l beta^(-l)/l and D=sum_l d_l<infinity. Then d_l~c l^-3/2, c=1/(theta_0 sigma sqrt(2pi))≈0.07117565. A standard convolution argument (included below) yields
 **b_l ~ [e^D/(theta_0 sigma sqrt(2pi))] l^(-3/2) beta^l.**
This identifies the sharp exponent, the correct polynomial factor, AND an exact convergent-series expression for the positive amplitude. This is the seam-count analogue of a first-hit ballot law; we are not asserting no intermediate nonseam drop.

Convolution proof without an extra theorem: d_l>0 (positive log increment has positive probability), and d_l bounded above/below by multiples of (l+1)^(-3/2). For fixed j, the j-fold convolution satisfies (d^{*j})_l~j D^(j-1)d_l: split each convolution at a fixed K from both endpoints, take l->infinity, then K->infinity; the central part is O(l^-3/2 K^-1/2) by the comparison envelope and the corresponding bound for the lower convolution. The comparison envelope convolves into a constant multiple of itself, so ratios (d^{*j})_l/d_l are bounded by a constant exponential in j uniformly l. Sum with 1/j! by dominated convergence; sum j D^(j-1)/j!=e^D.

## 4. Exact early densities
Compute p_l for l=1,...,5 by counting K_0-paths that end on the lth seam at odd time r<=700, with exponent sum s<=floor(log2(3^r)). Use a DP indexed by surviving seam count, residue lump, time, and exponent sum, forwarding every seam as a transition to C for the next block. Weight each counted word by 2^-s; sum as exact BigInt with denominator 2^T, T=floor(log2(3^700))=1109. The missing time tail for each p_l is bounded by sum_(r>700) q^r<6.3e-16 because A_r>=1 at the qualifying endpoint. Exact counts converted to display decimals:
 p=[.00019242562460698725,.000004872695588962193,9.519543256317686e-8,1.6964306219545769e-9,2.8873525803347483e-11].
Apply n b_n=sum_(j=1)^n p_j b_(n-j) (differentiate the identity) for
 b=[.00019242562460698725,.0000024548616049837907,3.220181411102178e-8,4.332267275082968e-10,5.934785539792253e-12].
These are lower truncated approximations; propagating the positive p-error bounds gives rigorous thin upper intervals. In particular five-seam no-drop density is about 5.935e-12. This does NOT bound the count in a given finite interval without also paying the total waiting-time/cylinder budget.

### Reproducible BigInt replay
```js
const R=700,T=(3n**BigInt(R)).toString(2).length-1,L=5;
const inv=[1,5,7,8,4,2],rep=[1,2,7],trans=rep.map(a=>
 Array.from({length:6},(_,j)=>{let z=(3*a+1)*inv[(j+1)%6]%9;
 return z===7?2:[1,4].includes(z)?0:1}));
let f=Array.from({length:L},()=>Array.from({length:3},()=>Array(T+1).fill(0n)));
f[0][2][0]=1n;
let hits=Array(L).fill(0n),pow=1n;
for(let r=1;r<=R;r++){
 pow*=3n;let cut=pow.toString(2).length-1;
 let nf=Array.from({length:L},()=>Array.from({length:3},()=>Array(T+1).fill(0n)));
 for(let l=0;l<L;l++)for(let i=0;i<3;i++)for(let j=1;j<=6;j++){
  let q=Array(6).fill(0n);
  for(let s=j;s<=T;s++){
   let z=s%6;q[z]+=f[l][i][s-j];
   if(i===2&&j===4){if(s<=cut)hits[l]+=q[z]<<BigInt(T-s);
                   if(l+1<L)nf[l+1][2][s]+=q[z]}
   else nf[l][trans[i][j-1]][s]+=q[z];
  }
 }
 f=nf;
}
let p=hits.map(x=>Number(x>>BigInt(T-64))/2**64),b=[1];
for(let n=1;n<=L;n++)b[n]=p.slice(0,n).reduce((v,x,i)=>v+x*b[n-i-1],0)/n;
console.log({T,p,b});
```

## 5. Structural archive
- [Phase-conditioned Gilbreath renewal](https://github.com/eliottcassidy2000/math/blob/a1eed5510eef523b8d2b76365b72964ed41caf2c/research/erdos-gilbreath-phase-conditioned-renewal-affine-fibers.md): named return phase gives exact regenerative law, without identifying a random tape and actual consecutive primes.
- [October affine tail quotient](https://github.com/eliottcassidy2000/math/blob/a1eed5510eef523b8d2b76365b72964ed41caf2c/05-knowledge/results/collatz_tail_quotient_integration_20261009.md): keep affine offsets before comparing physical heights.
- [October Artin-coordinate strategy atlas](https://github.com/eliottcassidy2000/math/blob/78ab6f9258ed54a3c66faf7ba88952e674597fa0/05-knowledge/results/collatz_coalescence_20261004_proof_strategies_and_bold_predictions.md): exact distinction between cyclic residue expressibility and actual height.
This provides a forward seam-count analogue of the agents' backward clipped-address ballot. It improves the named descent certificate count but does not give a pointwise certificate for every integer. The gap between exponential seam-count extinction and much slower odd-time extinction is precisely the marked waiting-time coordinate.
