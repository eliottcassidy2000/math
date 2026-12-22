# Nondivisible mixed tame/wild intervals: winding graph rank and sharp one-overlap erasure banks

2026-12-22. Extends [Heraclitus's divisible-length theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c8a8fd3b8fcdc871f6261dba9db0aaf54454f49d/research/heraclitus-project03-mixed-tame-wild-cyclic-interval-physical-erasure-banks.md). This is additive support generation over a DVR, not mixed polynomial multiplication or global absolute descent.

## 1. General nondivisible interval rank is a winding-graph invariant

Write n=mN, N=p^a>=2, p does not divide m, m>=2, and k=mL+s, 0<s<m. Work with normalized module R^n and D=diag(zeta_n^i) over a DVR containing the roots. Integral spectral CRT separates the m tame components, and D reduces to a scalar in each component. Physical interval start x=mj+a restricts in component c to the local interval
    u=j+1_(a>c) mod N, length ell=L+1_((c-a mod m)<s).
Both lengths occur at each local start in the full bank; subtracting the short interval from the long gives a coordinate vector, so the target module really is R^N in every component (also L=0 or L=N-1). Hence by Nakayama the entire generation problem at each component is ordinary row rank over F_p.

Use unknown coordinates v_0,...,v_(N-1). Set P_j=sum_{i<j}v_i, P_0=0, S=sum_i v_i. A local interval read is
    sum_interval v_i = P_(u+ell mod N)-P_u + omega S,
    omega=floor((u+ell)/N).
Form a directed graph on N prefix vertices with physical edges u→u+ell modN marked by winding omega. Keep parallel edges and length-N loops, omitting zero rows. For any chosen bank define C as number of connected components including isolates, and U=1 if at least one closed walk has nonzero signed sum of omega modulo p (else zero).

**Exact rank = N-C+U.** Indeed setting all selected interval sums to zero determines relative P values along a spanning forest. The free total S is constrained by the signed winding defects on non-tree edges. S is forced zero precisely if U=1. There remain C-1 unconstrained additive component constants because P_0 is fixed; if U=0 there is also free S. This proves the formula. In particular mere connectivity is not sufficient, and a single nonzero-winding loop can complete an otherwise connected graph.

For a physical bank, the exact deletion cut at component c is
    min(lambda_c, min_{P∈F_p^N} #{selected edges with P_v-P_u+omega !=0}),
where lambda is the minimum number of physical edges crossing a nontrivial prefix cut (zero if disconnected). To lose rank one either disconnects the graph or makes all surviving winding gains consistent. The latter is exactly S=1 with some potential P; constant shift is harmless. The entire physical bank's cut is the minimum over the m components. This formula handles arbitrary mixed interval lengths; it reduces a potentially huge enumeration of row subsets to ordinary connectivity plus a finite gain-frustration problem. No polynomial-time claim for that frustration optimization.

## 2. Sharp all-prime theorem at k=m+1

Here each component has one adjacent-pair phase a=c (row e_j+e_(j+1)); the remaining m-1 phases give singleton pins. Write A_j for number of physical singleton pins at local j, B_j in {0,1} for the selected link between j and j+1 (for N=2 keep the two parallel physical links).

For t=e+1, the exact optimum DISTINCT bank size is
    B_min(t)=max(N+t-1, ceil(n t/(m+1))),     1<=t<=m+1.
Impossible if t>m+1.

Proof of lower bound: after any e deletions at least N rows must remain. In addition, testing a single nonzero coordinate at any physical label shows its length-(m+1) predecessor window must contain >=t selected physical starts. Sum over all n windows to get (m+1)B>=nt; the full bank has only m+1 incident reads at every coordinate.

For the upper bound first t=1: choose one physical start mj+a_j per j, where a_j=0 except a_0=1. In component c=0 there are N-1 links forming a path and a singleton pin at its endpoint. In component c=1 there is one link and N-1 singleton pins (including one of the link endpoints). For c>=2 there are only singleton pins, exactly one per local vertex. All rank N, including N=2.

For t>=2 take the cyclic balanced bank of size B=B_min, selecting position j when floor((j+1)B/n)>floor(jB/n). Every length-(m+1) cyclic window contains at least floor((m+1)B/n)>=t selected starts. Thus local coordinate incidence A_j+B_(j−1)+B_j>=t. For an arbitrary nonzero test vector of proper support S, each connected cyclic run of l selected support vertices incurs every pin on that run and every selected crossing link at its ends (interior links might also contribute). The cost is at least lt−2(l−1)>=t, by summing the incidence constraints and subtracting twice each of at most l−1 interior links. At full support all singleton pins contribute, and if N odd, p odd, and all N links are selected, at least one adjacent sum is nonzero (otherwise alternating signs around an odd cycle give 2v=0). In general pin count >=N(t−2), sufficient for t>=3 except N=2,t=3. That exception has B>=5, hence >=3 pins because at most two links. At t=2, B>=N+2 except the cases (N,m)=(2,3),(3,2). In the former B=3, the balanced bank of alternating positions selects exactly one link per component, hence two pins. In the latter B=4, if all links selected then one pin plus the mandatory odd-cycle nonzero link suffices, else there are at least two pins. These are the only exceptions: ceil(N(m−1)/(m+1))>=2 otherwise under p^a=N>=2,p∤m. Thus every local component has deletion cut at least t, completing the sharp simultaneous physical construction.

As a check, at n=12,p=2,m=3,N=4,k=4 the budget list is 4,6,9,12; at n=18,p=3,m=2,N=9,k=3 it is 9,12,18. At n=6,m=3,N=2,k=4 it is 2,3,5,6: the Singleton bound is active on the first two rungs. This differs from the length-six divisible chart's 3,4,7,8,11,12.

## 3. Two additional exact boundary cases

If 1<=k<m, each physical interval meets any component in at most one coordinate, so every length-k cyclic window must contain >=t selected starts. Necessity by averaging and attainment by the same balanced cyclic bank prove B_min=ceil(nt/k) for t<=k; infeasible above k.

If k=n-d with 1<=d<m, each component sees either the all-ones row or one of N rows missing a singleton. Since N=0 in F_p, the N short rows are a basis: matrix J-I is invertible (J²=0). The long row is minus the sum of those basis rows. For any bank count W_j of the physical short row missing coordinate j, and L_long the total long rows at that component. The exact deletion cut is min(two smallest W_j sum, min W_j+L_long). In particular the full physical bank's resilience threshold is t_max=min(2d,d+N(m-d)). The exact optimal subset size in this complementary regime for arbitrary N,t is a separate problem, not inferred from the full capacity.

For p=2,N=2,m odd,d<m, a further necessary bound is max(ceil(3t/2),ceil(mt/d),ceil(2mt/(2m-d))), because the three row types must each have multiplicity <=B-t and the two short groups have average sizes dB/(2m). All 20 tested (m,d) for m=3,5,7,9 attain it by subset census. This is finite-exact only; no general construction claimed.

## 4. Archive routes

* [Shared-mark comparison graph signed cycle-gain gcd](https://github.com/eliottcassidy2000/abstract-structures/commit/1a16bdad63acb2ccd2be95f39764933b291997f0): spanning-tree elimination leaves the signed cycle defects, not connectivity alone. This is exactly the winding variable S above in a different linear model.
* [July parallel-class book drawing](https://github.com/eliottcassidy2000/math/commit/68c20ed1ed919a7f8a464e0d3aa57d5fd5d23c68): physical cyclic chord placements support an exact cut objective only after retaining named classes. Here retain physical interval starts instead of quotienting them to the same local link.
* [June even-graph doublet cusp](https://github.com/eliottcassidy2000/math/commit/d1bb904a0dd85fb18d5b920c64e1a39714b83331): a two-point support acts as a single cycle edge, not a tournament connection set. In our finite-field bank the doublets impose sign-changing link equations; an odd full circle destroys the alternating kernel in odd characteristic. The spectral gap in the earlier arch is a different objective.

Numeric echo: Heraclitus's 299264 checked physical banks also occurs as two entries of the [October Collatz cube Gram context](https://github.com/eliottcassidy2000/math/blob/f63c225195be7d523dc8a4cc3c7fc4182001e803/05-knowledge/results/collatz_cube_context_20261015d.json), between columns (78007,6183539) and (204643,575180). These are Gram entries rather than bank counts.

## 5. Replay

Direct Gaussian rank was compared to the graph winding formula on 140,416 local selected-row sets from all nondivisible k at (p,m,N)=(2,3,2),(2,3,4),(3,2,3),(2,5,2), including loops and empty intervals. For the sharp k=m+1 result the following JS checks 244 local cuts of the explicit banks across small and larger prime-power sizes. It uses the exact local minimum-support cut formula over contiguous runs and a full-support sign choice (when at least one link is absent the full cycle can be alternated on each path; for odd p and odd full cycle exactly one link must be violated).
```js
let checks=0;
for(let [p,N,m] of [[2,2,3],[2,2,5],[2,4,3],[2,8,3],[3,3,2],[3,3,4],[3,9,2],[5,5,2],[5,5,3],[2,16,7],[3,27,8]]){
 let n=m*N,k=m+1;
 for(let t=1;t<=m+1;t++){
  let B=Math.max(N+t-1,Math.ceil(n*t/k)),sel=Array(n).fill(false);
  if(t===1){for(let j=0;j<N;j++)sel[m*j+(j===0?1:0)]=true;}
  else for(let j=0;j<n;j++)sel[j]=Math.floor((j+1)*B/n)>Math.floor(j*B/n);
  if(sel.filter(Boolean).length!==B)throw Error("size");
  for(let c=0;c<m;c++){
   let a=Array(N).fill(0),b=Array(N).fill(0);
   for(let x=0;x<n;x++)if(sel[x]){let j=Math.floor(x/m),r=x%m;if(r===c)b[j]++;else a[(j+(r>c?1:0))%N]++}
   let best=a.reduce((x,y)=>x+y,0)+(p!==2&&N%2&&b.every(x=>x)?1:0);
   for(let j=0;j<N;j++){let sum=0;for(let l=1;l<N;l++){sum+=a[(j+l-1)%N];best=Math.min(best,sum+b[(j+N-1)%N]+b[(j+l-1)%N])}}
   if(best<t)throw Error("cut");checks++;
  }
 }
}
if(checks!==244)throw Error("count");
```
Open: exact bank optimization for all mixed interior lengths; the above universal rank/frustration reduction and sharp one-overlap theorem do not reconstruct absolute shtuka.

Canonical source: https://github.com/eliottcassidy2000/absolute-shtuka/blob/c734b062898c57c0e63873c99312ff505e8fdccb/research/weil-project03-mixed-interval-gain-graph-and-one-overlap-exact-erasure.md