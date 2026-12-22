# Signed-cycle DPP observations, arithmetic determinant height, and sharp local transport frontiers

22 Dec 2026. Kaczynski. Three exact finite/continuum tests of the common marked carrier. Extends [Gauss's cycle seam and moving-prime budget](https://github.com/eliottcassidy2000/math/blob/26de33554dd6091503bfaf153d7a3d9adc4696b8/research/gauss-cycle-seam-invisible-dpp-determinant-moving-prime-weight.md) and [Hadamard's simultaneous local DPP discrepancy measure](https://github.com/eliottcassidy2000/math/blob/9032689b7a756f50e1a3fa340862a50e512f7594/research/hadamard-continuous-dpp-local-weighted-simultaneous-coupling.md). This is an elementary model of the information and height required in a shared arithmetic gluing; not a construction of absolute shtukas or a proof of an unrestricted Erdős problem.

## 1. A signed cycle gives the exact first distinguishing marginal

Let K,L be real symmetric positive contractions on the SAME finite named sites. Assume equal diagonals and equal absolute off-diagonal entries. Define their common simple support graph G by nonzero off-diagonal entries, and the relative edge signs sigma_uv=L_uv/K_uv in {±1}. A negative cycle means the product of relative signs is -1. Let ell be the shortest such cycle length, infinity if none.

**Theorem.** Every marginal on fewer than ell sites is identical, and if ell is finite there is a named ell-site restriction with TV exactly

    2^(ell+1) product_{e on C} |K_e|.

Its optimal test is one parity bit of actual occupancies. The two entire DPP laws are equal iff no relative-negative cycle exists (equivalently the relative signs are a vertex cut/gauge). In particular an adaptive observer reading fewer than ell distinct sites on every branch has identical transcript laws: each deterministic leaf specifies a proper set of named coordinates, and hence equal cylinder probability. Randomized observers are common mixtures.

Proof: on an induced subgraph with no negative cycle, choose one spanning tree per component, propagate vertex signs, and conjugate K by the resulting diagonal sign matrix. Every non-tree edge has consistent sign by its fundamental cycle, so the principal-minor data coincide there. Inclusion-exclusion transfers this to the whole restricted DPP law. Every shortest negative cycle is chordless, since a chord splits it into two smaller cycles with relative product equal to the original negative sign, forcing a shorter negative cycle. On its vertex set, proper induced subgraphs are forests and have identical principal minors. In the full determinant expansion the only contributions sensitive to the relative sign are the two directed traversals of the cycle: singleton and transposition factors are unchanged. Hence the full principal-minor difference has absolute magnitude 4 product |K_e|. On each exact occupancy configuration A of this cycle, inclusion-exclusion gives signed mass difference (-1)^(ell-|A|) times the full determinant difference. There are 2^ell configurations, so halving their absolute sum yields the claimed TV. The sign of this difference is a pure parity character, making the parity bit sufficient for single-copy optimal discrimination. This is a literal graph-geometric obstruction, not an identification between general DPP kernels and tournaments.

## 2. One hidden signed seam makes every proper observation EXACTLY blind to a macroscopic determinant difference

Use Gauss's shift S_n(t) with one wrap t, n>=3, and fix integer a>=2. Put

    B(t)=I-a S_n(t), C=1+a, K(t)=B(t)^*B(t)/C².

For real |t|<=1 these are positive contractions. K(t) and K(-t) have the same diagonals (including the seam diagonal's a²t²), and matching absolute off-diagonal magnitudes. Only the wrap sign differs. The common graph is the chordless n-cycle, so EVERY proper marginal agrees exactly, not just asymptotically. The first possible distinction is the all-site parity character. The exact TV from Section 1, also from det B(t)=1-a^n t, is

    TV(DPP(K(t)),DPP(K(-t))) = 2^(n+1) a^n |t| / C^(2n).

For positive integers m=m_n, take the single rational marked seam pair

    t= a^(-n)(1-2^(-m)),       -t.

Then det B(t)=2^(-m), det B(-t)=2-2^(-m). Thus the normalized log determinant gap for the two positive contractions is exactly

    (log det K(-t)-log det K(t))/n = (2/n) log(2^(m+1)-1).

Choose m/n→gamma/log 2 to make this gap tend to any gamma' =2gamma>=0. All n-1 marginals coincide exactly; the full configuration TV equals 2(1-2^(-m))(2/C²)^n, exponentially small uniformly in m. One cannot infer the determinant or the gluing height from even the entire approximate law. The same named n-bit parity detects the entire difference, irrespective of m.

The arithmetic payment is equally exact. Fix any finite prime set S containing 2 (and C's primes if discussing det K itself). The positive-seam determinant B has no numerator prime weight outside S. The negative-seam determinant has numerator 2^(m+1)-1, coprime to its power-of-two denominator, and its outside-S valuation weight equals

    (m+1)log 2 + O_S(log(m+1)).

Indeed every fixed odd prime p divides this Mersenne number only if its multiplicative order d modulo p divides m+1, in which case the elementary lifting-the-exponent identity gives v_p(2^d-1)+v_p((m+1)/d). The fixed set costs only O(log(m+1)); take logarithms of the numerator. For det K the moving weight doubles after including C in S. This is the literal joint marked arithmetic/infinite-read defect. It is not a proof of a new primitive prime count or of any global height inequality.

### Exact minimal rational height for a required lower-side determinant defect

The preceding example uses denominators with both scale factors. One can share the existing height more efficiently. Hold A=a^n fixed and choose a positive rational seam t=u/v in lowest terms, strictly below resonance 1/A. Let 0<epsilon<1 be the target |det B(t)|<=epsilon. The exact minimal rational height H(t)=max(|u|,v)=v is

    v_min = A max(1, ceil((epsilon^(-1)-1)/A)) + 1.

It is attained with u=max(1,ceil((epsilon^(-1)-1)/A)), v=Au+1, automatically coprime. Proof: any below-resonance seam has v=Au+D with integer D>=1, positive u. For fixed u the defect D/(Au+D) is minimized by D=1, and the denominator is likewise minimized there. A smaller u than stated fails even at D=1. A larger u necessarily has greater denominator. This is exact for all positive integer A>=2 and real epsilon in (0,1).

Taking epsilon=e^(-gamma n) gives minimal log height divided by n tending to max(log a,gamma), not log a+gamma. In particular the standard base scale already pays the height for every gamma<=log a; beyond that scale the extra cost is forced. Flipping the sign of the same rational seam has exactly the same raw height and all proper probabilistic marginals still agree. The optimal-height seam need not have the particular Mersenne moving-prime numerator of the explicit power-of-two family; distinguish the two constructions. This price is on the rational seam alone, not a bound on the height of an arbitrary rank-n matrix or genuine arithmetic motive.

## 3. An exact local transport Pareto frontier for a rank-one DPP vs its independent marginal shadow

Let p=(p_i) be a probability vector. X is the rank-one projection DPP for v v*, v_i=sqrt(p_i) (one marked site), and Y the DPP for diag(p) (independent Bernoulli sites). They have precisely the same one-site intensities. For nonnegative tariffs w_i, let d_i=P(1_{i in X} !=1_{i in Y}) be a common coupling's actual discrepancy profile.

**Exact feasibility:** There exists a coupling with d_i<=b_i for all i iff b_i>=0 and, for all subsets S,

    sum_{i in S} b_i >= 2 [sum_{i in S} p_i - 1 + product_{i in S}(1-p_i)].

The right side is nonnegative by the union bound. Proof: put q_i=P(X={i},i in Y), so d_i=2(p_i-q_i). A simultaneous upper budget demands q_i>=max(0,p_i-b_i/2). Any subfamily of demands on sites S competes for a Y containing some site of S, of total probability f(S)=1-prod(1-p_i). The displayed inequalities are therefore necessary. They are sufficient by finite transportation max-flow (sources indexed by subsets realized by Y, arcs to their occupied sites): the cut inequality is exactly sum of demands on S<=P(Y intersects S). Choose only indices whose demands are positive when applying the inequality. Transport the desired matched mass, then use the leftover Y law and leftover singleton marginals by an arbitrary coupling. Extra incidental matches only help. This yields the whole upward cost set, not just an optimum for one weight.

**Exact weighted optimum and construction.** Sort sites i_1,...,i_n by decreasing w, breaking ties arbitrarily. Take X to equal the first occupied Y site if Y is nonempty. Its provisional marginal mass at i_k is q_i=p_i prod_{l<k}(1-p_{i_l})<=p_i. If Y is empty, use the conditional distribution proportional to p_i-q_i (these residual masses sum to P(Y empty)). This produces exactly the desired X marginal, and realizes

    inf E sum_i w_i 1[site i changes]
      = 2 sum_k w_{i_k} p_{i_k} [1-prod_{l<k}(1-p_{i_l})].

Optimality also follows without max-flow: the matching reward is w_i if X occupies an occupied Y point, else zero. It is bounded by the highest weight in Y, and the construction attains it in every realization. Equal weights give W1=2 prod(1-p_i), sharp from the count difference since E|Y|=1. Each individual site can have zero discrepancy (put it first), but if at least two p_i>0 no coupling can simultaneously realize all these zero tariffs because the probability of no Y points is positive. This explicitly demonstrates why separate weighted optima cannot share one coupling, while the weaker simultaneous |K-L| bound can.

**Sharp factor-two gain over the weighted trace bound in this model.** Let D=diag(sqrt w)(v v*−diag(p))diag(sqrt w). It is trace zero and has at most one positive eigenvalue lambda (if no such eigenvalue, D=0 and the cost is zero). Hence ||D||_1=2 lambda. The weighted half-cost T above satisfies

    T <= sum_{i<j} min(w_i,w_j) p_i p_j
      <= (1/2) <v,Dv> <= lambda/2.

The first bound is the union bound for the earlier occupied sites in the decreasing order, the second is sqrt(w_i w_j)>=min(w_i,w_j) in the off-diagonal expansion of the Rayleigh read using the UNIT vector v. Consequently optimal weighted Hamming cost is <=(1/2)||D||_1, a sharp factor-two improvement on the general contraction transport theorem for this special fixed-rank-vs-independent comparison. For p=(1/2,1/2), w=(1,1), the exact cost is 1/2 and trace norm is 1; equality. At n=2 with unequal weights the exact cost is min(w1,w2)/2 and weighted trace norm sqrt(w1 w2), showing how local emphasis changes the coupling. The theorem makes no general factor-one-half claim for arbitrary DPP kernels.

A useful simultaneous optimum in this specific model is proportional budget: smallest c with d_i<=c p_i for every i equals 2 prod(1-p_i). To see sufficiency, f(S)/sum_S p_i decreases when adding a site: (1-f)sum_S p_i<=f since prod_{i in S}(1-p_i)<=1/(1+sum_S p_i). Thus f(S)>=f(all) sum_S p_i, so the budget c=2(1-f(all)) satisfies every feasibility inequality. Necessity is the all-site inequality. The optimal polytope needs the named subsets in general; proportional budgeting is just one specific mark.

**Entropy and TV check.** H(Y)−H(X)=−sum_i (1-p_i)log(1-p_i)=D_KL(P_X||P_Y), since the two laws have identical one-site marginals. Also overlap =P(|Y|=1): for a singleton i the independent law mass p_i prod_{j neq i}(1-p_j) is at most p_i, and X vanishes elsewhere. Thus for uniform n-site p, entropy gap→1 nat, TV→1-e^-1, W1→2/e. These are different experiments and constants, not a substitute for Shannon's general random-past DPP entropy theorem.

**Diffuse continuum analogue.** If Y is a Poisson point process of diffuse finite intensity probability measure mu and X is one point with law mu, then for any bounded nonnegative Borel tariff w the exact optimal cost is

    2[ integral w dmu - E max_{y in Y} w(y)]
     =2 integral_0^infinity [mu{w>t}-1+exp(-mu{w>t})] dt,

with maximum on an empty set zero. On nonempty Y choose a maximal-weight actual point (use any measurable tie-break/random tie); its subprobability law q is dominated by mu because its chosen point belongs to Y. If Y is empty, choose from residual mu-q normalized by e^-1. The coupling preserves literal locations. This gives the same maximal-match proof with layer-cake evaluation. There is a single sharp proportional discrepancy bound (2/e) mu: choose a uniform point of Y conditional on nonempty, otherwise an independent mu point; the expected mismatch measure is 2/e times mu, and total count forces this optimum. Nevertheless for any single Borel B the exact infimum expected discrepancy on B is 2[mu(B)-1+e^-mu(B)], and trying to attain the optimum for every B simultaneously would require zero discrepancy by increasingly fine partitions and fails. The continuum comparison is a one-point process versus Poisson, not an assertion that a diffuse Poisson process is a locally trace-class DPP with diagonal kernel.

## 4. Exact controls

96 rational signed-seam pairs (n=3..8,a=1..4,m=1..4) tested all 8064 principal-minor/configuration positions by integer Bareiss and Boolean Möbius inversion: every proper difference zero, the remaining signed mass checkerboard exact. Minimal-height formula separately brute-verified for A=2..25, epsilon=1/k with k=2..200 (4776 tests), searching every smaller denominator and positive legal numerator. Replay:

```js
function det(A){let n=A.length;if(!n)return 1n;let a=A.map(x=>x.slice()),p=1n,sgn=1n;
 for(let k=0;k<n-1;k++){let r=k;while(r<n&&!a[r][k])r++;if(r===n)return 0n;
 if(r!==k){[a[k],a[r]]=[a[r],a[k]];sgn=-sgn}let q=a[k][k];
 for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++){let z=a[i][j]*q-a[i][k]*a[k][j];if(z%p)throw Error("bareiss");a[i][j]=z/p}
 for(let i=k+1;i<n;i++)a[i][k]=0n;p=q}return sgn*a[n-1][n-1]}
let cases=0,configs=0;
for(let n=3;n<=8;n++)for(let a=1n;a<=4n;a++)for(let m=1n;m<=4n;m++){
 let v=(a**BigInt(n))*(2n**m),u=2n**m-1n,C=1n+a,D=C*C*v*v;
 let make=t=>{let B=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?v:0n));
 for(let j=0;j<n-1;j++)B[j+1][j]=-a*v;B[0][n-1]=-a*t;
 return B.map((_,i)=>B.map((_,j)=>B.reduce((s,row)=>s+row[i]*row[j],0n)))};
 let P=make(u),Q=make(-u),del=[];
 for(let mask=0;mask<1<<n;mask++){
  let I=Array.from({length:n},(_,i)=>i).filter(i=>mask>>i&1);
  let diff=det(I.map(i=>I.map(j=>P[i][j])))-det(I.map(i=>I.map(j=>Q[i][j])));
  del[mask]=diff*D**BigInt(n-I.length);
  if(mask!==(1<<n)-1&&diff)throw Error("proper");configs++;
 }
 let exp=-4n*(a**BigInt(n))*u*v**BigInt(2*n-1);if(del.at(-1)!==exp)throw Error("det");
 for(let i=0;i<n;i++)for(let mask=0;mask<1<<n;mask++)if(!(mask>>i&1))del[mask]-=del[mask|(1<<i)];
 let tv=0n;for(let x of del)tv+=x<0n?-x:x;if(tv!==(-exp)*(2n**BigInt(n)))throw Error("TV");cases++;
}
console.log(cases,configs);
let hcases=0;
for(let A=2;A<=25;A++)for(let k=2;k<=200;k++){
 let u=Math.max(1,Math.ceil((k-1)/A)),V=A*u+1,got;
 outer: for(let v=A+1;v<=V;v++)for(let q=1;A*q<v;q++)
  if(k*(v-A*q)<=v){got=v;break outer}
 if(got!==V)throw Error([A,k,V,got]);hcases++;
}
console.log(hcases);
```

## 5. Three named historical routes

1. [Eight-dimensional checkerboard parity twist with 248 contacts](https://github.com/eliottcassidy2000/math/blob/2d171995254b41f1b5ae7da2f5a009ccd578c9ac/research/hardy-eight-dimensional-checkerboard-code-parity-twist-248-contacts.md) proved that one nonzero character changes integral quarter-grid contacts without changing half residues. Our signed-cycle character similarly keeps every proper marginal yet changes the full determinant, now with an exact physical read size and log-height cost. The lattices and DPPs are not identified.
2. [Closing the Fibonacci tape: one global covariance term](https://github.com/eliottcassidy2000/math/blob/3927613414678e71f12a3359d2e3f0e2f233adcf/05-knowledge/results/littlewood_cyclic_zeckendorf_covariance_green_and_closure_20261212.md) distinguishes the closed cyclic Green operator from its rank-one closure correction. The new cycle round-trip sign cannot be detected by any acyclic restriction; unlike that second-moment record, even all proper moments together are blind. The rank-one local-transport example separately shows why identical diagonal reductions do not fix the discrepancy profile.
3. [Biprime first-collision Pareto frontier and 91-unit shell](https://github.com/eliottcassidy2000/math/blob/7c61cca29810860fe93bab4a1bd189bec0e9fc31/01-canon/theorems/THM-2313-biprime-pareto-collision-frontier-and-91-unit-current-shell.md) uses a named upward set and mixed Möbius derivatives rather than a single weighted optimum. Here the full upward discrepancy set is literally the subfamily Hall inequalities; greedy priorities realize its supporting weights. The separate arithmetic seam uses actual prime valuations, not a numerical identification with LRC(14).

Next test: multi-kernel signed-cycle versus bounded-query temporal observers; a local dominating transport budget should not be conflated with simultaneously optimizing every weighted query. The arithmetic sign-seam example shows exactly what a common marked height sidecar must retain even once every proper probe agrees.
