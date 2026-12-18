# Three Pollock fronts: a thinner balanced exceptional set, repair cuts, and a dyadic obstruction

## 1. Balanced tetrahedral exceptional set of size O(X^(5/6+epsilon))

For each fixed balance tolerance eta>0, all but O_{eta,epsilon}(X^(5/6+epsilon)) integers N in [X,2X] are sums of five distinct positive tetrahedral numbers with indices 5 mod 6, each summand within eta·N/5 of N/5. This improves the [archived fixed-box exponent 13/15](https://github.com/eliottcassidy2000/math/commit/b95bcefb2f982f793dfdefab72cc6765e6c53486). It does not imply that any fixed missed starting value is covered as X grows, and it does not solve Pollock.

Use the prior notation F(x)=36x³−x, H asymptotic to X^(1/3), a fixed positive box I=(uH,vH], and V(β)=∫_I e(β F(x)) dx. Set Q=cH with c>0 fixed small enough that on the arcs |β|≤2Q/(qH³), one has |βF′(x)|≤1/(4q) throughout the box. The arcs q≤Q are disjoint for large H. Let C_q(a,b)=∑_(r mod q)e((aF(r)+br)/q). For (a,q)=1, the gcd of all nonconstant coefficients with q divides 36. Removing that bounded common factor and applying the [classical complete polynomial sum bound](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/CD5D0BA3DE74915CF49C2BF72DC10DC8/S0008439500010213a.pdf/the-estimation-of-complete-exponential-sums.pdf) gives |C_q(a,b)|≪_epsilon q^(2/3+epsilon) uniformly in b. For b=0 the earlier unshifted estimate |C_q(a,0)|≪_epsilon q^(1/2+epsilon) still applies.

Expand e(aF(x)/q) in discrete Fourier characters. For a nonzero b mod q, the phase βF(x)−bx/q has monotone derivative staying at distance at least (min(b,q−b)−1/4)/q from the integers. The first-derivative exponential sum bound is O(q/min(b,q−b)). The zero mode is V+O(1) uniformly: Euler summation reduces the error to an endpoint term and the integral of the periodic sawtooth times (e(βF))′. Expand the sawtooth by Fourier frequencies m≠0. Each integral with amplitude βF′ is O(1/|m|) by the first derivative integral bound and bounded variation of the amplitude, and the sawtooth contributes O(1/|m|) again. One can first use finite Fejér sums and pass to the limit by dominated convergence. Summing the modes gives the improved approximation
```
S(a/q+β) = M(a/q+β) + O_epsilon(q^(2/3+epsilon)),
M(a/q+β) = C_q(a,0)V(β)/q .
```
Here the log from the nonzero modes is absorbed in epsilon. The main term and its tails are those of the previous proof, now with Q asymptotic to H; the singular series and real-box density still give a uniformly positive main term of order H² on the interior target interval.

On the arcs, the new error E gives |S⁵−M⁵|²≪|E|²|M|⁸+|E|¹⁰. Integrating term by term with z=H³β and |M|≪ H q^(−1/2+epsilon)/(1+|z|) gives
```
integral_major |E|²|M|⁸ ≪ H⁵ sum_q q^(−5/3+epsilon) ≪ H^(5+epsilon)
integral_major |E|¹⁰ ≪ H^(−3) Q sum_{q≤Q} q^(20/3+epsilon) ≪ H^(17/3+epsilon).
```
The minor arcs, via [Weyl's estimate](https://www.math.purdue.edu/~twooley/publ/1995%20tws.pdf), have sup |S|≪ H^(3/4+epsilon): Dirichlet denominators are >Q and ≤H³/Q, so all three terms in Weyl's bracket are O(1/H). The prior polynomial Hua eighth moment gives O(H^(5+epsilon)), making the minor-arc square integral of S⁵ O(H^(13/2+epsilon)). Bessel then leaves O(H^(5/2+epsilon)) exceptional coefficients after comparing against H². The balance covering and repeated-index deletion from the prior argument cost only O_eta(1) boxes and O(H²) further targets. This is the asserted exponent 5/6.

## 2. The degree-two versus degree-three repair-cut distinction

For tetrahedra let x be the centered index, so T=(x³−x)/6. A matched pair of indices a±b has value sum 2T(a)+a b² in centered coordinates. For O(x)=(2x³+x)/3 the corresponding sum is 2O(a)+4a b². Thus the five-summand tetrahedral chart has two repair pairs plus a singleton; the seven-summand octahedral chart has three plus a singleton. Give the singleton a dummy partner to obtain a matching on 2k points, k=3 or 4. A balanced unoriented cut accepts a repair matching exactly when every edge crosses it (one plus and one minus endpoint). This is a finite compatibility panel, not an assertion that signed displacements solve the target.

Let L be the integer column span of the matrix whose rows are balanced complementary cuts and whose columns are the perfect matchings. **Its quotient has exponent exactly 2^(k−1)**. To prove the upper bound, the base k=1 has one cut and one matching. For adjacent cuts B,C that exchange i and j, adjoin the edge ij to a smaller matching on the remaining points. Any crossing of that smaller cut extends in exactly the two ways B,C. By induction this puts 2^(k−2)(e_B+e_C) in L. The folded Johnson graph of cuts is connected and has a triangle (fix k−1 labels and use three distinct completions). Edge sums along a triangle give twice one coordinate vector; walking along edges transfers this to all coordinate vectors. This proves the bound. It is sharp because each matching crosses exactly 2^(k−1) complementary cuts, so coordinate sum on L is divisible by 2^(k−1).

At k=3 there are 10 cuts and 15 matchings, binary rank 5, and exponent 4; at k=4 there are 35 cuts and 105 matchings, binary rank 14, and exponent 8. The exact Smith factors are (1 five times, 2 four times, 4 once) for k=3 and (1 fourteen times, 2 fourteen times, 4 six times, 8 once) for k=4. The five-slot repair graph is literally KG(5,2), the Petersen degree-three Moore graph: disjoint pairs are adjacent. The seven-slot analogue KG(7,2) is 10-regular and has triangles, so three available pair repairs are not a Moore graph degree. The replay computes the Smith multiplicities at each dyadic stage. This makes the local loss of information different for two versus three repair directions, much as a Moore tree must check that different branches really stay distinct. The analogy supplies a marked compatibility obstruction, not an argument that one of the needed positive representations must exist.

## 3. An elementary packet that every dyadic octahedral center misses

The [global theorem of Brady](https://academic.oup.com/jlms/article-abstract/93/1/244/2459335) proves representation by seven positive octahedral summands above exp(10^7); it does not require summands to be symmetric about one dyadic center. That extra requirement cannot prove the conjecture. For every power B≥4 of two, **all 4B targets O(B)+2Bh for −(2B−5)≤h≤2B+4** are missed by every positive seven-term chart consisting of three pairs a±b_i and a singleton j with a a power of two. The immediately preceding packet point h=−(2B−4) does work, as O(B−2)+6O(1).

Indeed a≥B is impossible since the six terms are at least 6O(B), larger than the entire target packet. A chart has value 6O(a)+4a∑b_i²+O(j) and 6O(a)≡2a mod 4a. The index map O is an isometry modulo powers of two because 3(O(u)−O(v))=(u−v)(2(u²+uv+v²)+1). Since 4a divides 2B, we must have j≡B+2a mod 4a. If j≥B+2 then positivity gives total at least O(B+2)+6=O(B)+4B²+8B+12, above the whole packet. For a=B/2 the congruence forces j≥2B, hence fails. For a≤B/4 the largest remaining j is B−2a. The maximum six-term value is 6O(a)+12a(a−1)². The deficit below O(B) is therefore at least
```
D(a)=O(B)−O(B−2a)−6O(a)−12a(a−1)²
    =4B²a+(24−8B)a²−(32/3)a³−(40/3)a.
```
It is concave for 1≤a≤B/4, with minimum D(1)=4B²−8B: the other endpoint exceeds it by B(2B²−15B+28)/6≥0. Thus every chart in the remaining cases is below the packet's lowest point. The graph-volume connection is exact: O(n+1)−O(n)=2n(n+1)+1 counts the square lattice Lee ball of radius n. The endpoints are separated by two such slices; the congruence, not the volume itself, makes them forbidden.

## Archive uses and replay

The [prior Pollock local-to-global ledger](https://github.com/eliottcassidy2000/math/commit/a2195afef8d952724e9aca95c241e797c17dd0c9) separates local feasibility from positive integer lengths; the [pairing-clock and folded phase memory](https://github.com/eliottcassidy2000/math/blob/main/research/paley-nine-petersen-seam-and-vertex-degree-laws.md) motivates reading labeled repair partners rather than just their counts; and the [earlier finite-section Fourier audit](https://github.com/eliottcassidy2000/math/commit/bc886e11fdc64e8446bb80c7f27cf21cb14692b4) motivates pricing the nonzero Fourier modes before paying the arc error.

```js

function match(V){
 if(!V.length)return [[]];
 return V.slice(1).flatMap((b,j)=>match(V.filter((_,i)=>i!==0&&i!==j+1)).map(Q=>[[V[0],b],...Q]));
}
function test(k){
 const V=Array.from({length:2*k},(_,i)=>i),cuts=[];
 for(let x=1;x<1<<(2*k);x+=2)if(V.reduce((s,j)=>s+(x>>j&1),0)===k)cuts.push(x);
 const cols=match(V).map(M=>cuts.reduce((s,c,i)=>M.every(([a,b])=>((c>>a^c>>b)&1))?s|(1n<<BigInt(i)):s,0n));
 const basis=new Map();
 for(let c of cols){
  if(c.toString(2).replaceAll("0","").length!==2**(k-1))throw Error("crossing mass");
  while(c){const j=c.toString(2).length-1;if(!basis.has(j)){basis.set(j,c);break;}c^=basis.get(j);}
 }
 return [cuts.length,cols.length,basis.size];
}
if(JSON.stringify([test(3),test(4)])!=="[[10,15,5],[35,105,14]]")throw Error("repair deck");


function smith(k){
 const V=Array.from({length:2*k},(_,i)=>i),cuts=[];
 for(let x=1;x<1<<(2*k);x+=2)if(V.reduce((s,j)=>s+(x>>j&1),0)===k)cuts.push(x);
 const M=match(V),A=cuts.map(x=>M.map(P=>+P.every(([a,b])=>(x>>a^x>>b)&1)));
 let r=0,q=1<<k,counts=[];
 while(r<A.length&&q>1){
  const before=r;
  while(r<A.length){
   let p=-1,j=-1;
   outer:for(let s=r;s<A.length;s++)for(let t=r;t<M.length;t++)if(A[s][t]&1){p=s;j=t;break outer;}
   if(p<0)break;
   [A[p],A[r]]=[A[r],A[p]];for(let s=r;s<A.length;s++)[A[s][r],A[s][j]]=[A[s][j],A[s][r]];
   let z=1;while(A[r][r]*z%q!==1)z++;
   for(let t=r;t<M.length;t++)A[r][t]=A[r][t]*z%q;
   for(let s=r+1;s<A.length;s++){const y=A[s][r];for(let t=r;t<M.length;t++)A[s][t]=(A[s][t]-y*A[r][t])&(q-1);}
   r++;
  }
  counts.push(r-before);
  for(let s=r;s<A.length;s++)for(let t=r;t<M.length;t++)A[s][t]/=2;
  q/=2;
 }
 return counts;
}
if(JSON.stringify([smith(3),smith(4)])!=="[[5,4,1],[14,14,6,1]]")throw Error("Smith factors");

```

## Follow-up: exact Moore shells and the sharp dyadic gap exponent

On a fixed balanced cut, label a repair matching by its permutation of the k opposite ports. Mark one port and permit swapping its partner with any other port's partner, keeping k−2 repairs. The star-transposition graph has degree k−1. Exact breadth-first search gives shells (1,2,2,1) at k=3 and (1,3,6,9,5) at k=4. The radius-two balls are exactly the degree-two and degree-three Moore ball sizes 5 and 10, but the repair graphs do not close there. Thus Moore-size local branching does not establish reachability of every chart state, before even considering a prescribed arithmetic target.

The upper gap in the marked octahedral packet is **Theta(B^(7/3))**: this is the order of the first represented target above O(B) in its residue class modulo 2B when the common center a must be dyadic. For an offset o(B³) the preceding bounds exclude a≥B and a=B/2; they also exclude a≤B/4 with singleton j≤B−2a. Write j=B+2ak with k positive odd. Let Q be the sum of the three squared pair displacements. Expansion gives
```
N−O(B) = 4a (kB²+2ak²B+R),
R = Q + ((4k³+3)a²+(k+3)/2)/3 .
```
Here R is integral because a²=1 mod 3 and k³=k mod 3. The marked residue forces B/(2a) to divide R. Since 0<R, Q≤3(a−1)², and k≥1, bounding term by term gives 2aR≤(32/3)(ak)³+(4/3)ak≤12(ak)³. Therefore ak≥(B/12)^(1/3), and the first term gives the lower gap bound. For the upper bound choose a dyadic a of size comparable to B^(1/3), with 8≤M=B/(2a)≤(a−1)²+1, and set k=1. Choose Q least nonnegative congruent to −(7a²+2)/3 mod M (the inverse of 3 is taken modulo M). Then Q≤(a−1)² and Q≡2 mod 8 for a≥4, so Legendre's theorem gives three squares. Each displacement is small enough for positive indices. Substitution gives the matching upper bound O(B^(7/3)). This yields order B^(4/3) consecutive excluded points in this growing residue progression, not an unrestricted omission.

```js
function shells(k){
 const init=Array.from({length:k},(_,i)=>i),D=new Map([[init.join(),0]]),Q=[init],out=[];
 for(const A of Q){
  const d=D.get(A.join());out[d]=(out[d]??0)+1;
  for(let j=1;j<k;j++){const V=A.slice();[V[j],V[0]]=[V[0],V[j]];if(!D.has(V.join())){D.set(V.join(),d+1);Q.push(V);}}
 }
 return out;
}
if(shells(3).join()!=="1,2,2,1"||shells(4).join()!=="1,3,6,9,5")throw Error("repair shells");
```
