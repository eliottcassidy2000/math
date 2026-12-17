# Dirichlet GRH in the total triangle count of an unlabelled tournament tower

The [regular triangle tower](https://github.com/eliottcassidy2000/math/blob/ec6adb2fdb741e828eceba148473834a9577ca1f/research/heraclitus_dirichlet_grh_unweighted_regular_triangle_tower_20261212.md) reads triangles through *marked* edges. The [coherent two-shore board](https://github.com/eliottcassidy2000/math/blob/ec6adb2fdb741e828eceba148473834a9577ca1f/research/dirichlet_grh_coherent_tournament_permutation_ports_20261212.md) can lose all residue information on forgetting the registration. Here a different construction uses only **total directed triangles and vertex number after construction**, no marked edge, weighted walk, or identified vertex in the read. It is an equivalent formulation, not a new arithmetic proof. The released Dirichlet theorem already has [independent Lean verification](https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/).

## Optimal signed event lift

Let e_1,e_2,… be any ±1 stream, and D_j its partial sums. Start at a directed triangle, and append two vertices for each event, without changing any old arc. The resulting odd tournament T_j on 2m+1 vertices (m=j+1) has one distinguished vertex during construction whose degree is m+D_j. Exactly |D_j| other vertices have deviation −sign(D_j) from m; all remaining degrees equal m. In particular, the maximum absolute degree deviation reads |D_j| without identifying the distinguished vertex.

For an odd tournament with outdegrees d_v, the number of cyclic triples is binom(2m+1,3)−Σ_v binom(d_v,2), since a transitive triple has one source. Its deficit from the regular maximum is (1/2)Σ_v(d_v−m)^2. If *some* vertex has deviation D, then the other deviations sum to −D, so their squared sum is at least |D|, using z²≥|z| for integers. Equality forces just the score profile above. Thus this nested lift realizes the absolute minimum
```
regular maximum − cyclic triples(T_j) = |D_j|(|D_j|+1)/2
regular maximum = (2m+1)m(m+1)/6.
```
No signal subtraction or additive linear baseline is necessary. Both size and global triangle count are unmarked integers.

**Construction.** In the regular two-tip move choose x→y. Choose any m+1 old vertices to beat x, and give every old vertex the opposite contact to y. Each old degree increases by 1, and both new degrees are m+1, whether or not the old board was regular. Call the distinguished vertex s.

* If the event increases |D|, prescribe s to lose to x before swapping its arc to x for an event +1; prescribe it to beat x before swapping for −1. This changes s by the required sign and puts the opposite shift on x.
* If it decreases |D|, pick an old vertex v carrying the opposite deviation to s. Prescribe v and s to have opposite contacts to x. Swap both those arcs, with s receiving the event sign and v the opposite sign. This cancels v's unit deviation and leaves x and y centered.

There is room to fill the remaining choices for the m+1 old vertices beating x: m≥1, and a two-vertex prescription always requires one in and one out. Event order when births tie can be any fixed order; a checkpoint includes both. These completion choices can be deterministic by birth labels, none of which is needed for the read. The correction at an inward step uses an actual outstanding unit of the opposite deviation; it does not remove or edit an old pair.

## One split class per modulus, with no zero cancellation

For fixed q let g=φ(q). Add positive events for primes p≡1 mod q and negative events whenever the reference b_q(X)=floor(Li_2(X)/g) advances, where Li_2(X)=∫₂ˣdt/log t. At X let Δ_q(X) be the global triangle deficit of the lift, and N_q(X) its order. Include q=1, interpreting the split class as all primes. Then
```
Dirichlet GRH at modulus q
 ⇔ for all ε>0,   Δ_q(X)=O_(q,ε)(X^(1+ε))
 ⇔ for all ε>0,   Δ_q(X)=O_(q,ε)(N_q(X)^(1+ε)).
```
Here GRH at q means the primitive characters inducing characters modulo q. The forward implication is the [standard explicit-formula error](https://academic.oup.com/qjmath/article/74/4/1505/7240642), with higher prime powers removed by the elementary O(√X log²X) bound and partial summation. For the reverse direction the exact triangle identity gives the square-root-with-epsilon split-class error. Partial summation and reinstating higher prime powers give
```
Σ_(n≤X; n≡1 mod q) Λ(n) = X/g + O_(q,ε)(X^(1/2+ε)).
```
For Re s>1, the Mellin integral of this centered sum multiplied by s equals
```
(1/g) Σ_(χ mod q) (−L'/L)(s,χ) − s/[g(s−1)].
```
The integral is holomorphic for Re s>1/2 by taking ε smaller on compact subsets (starting the integral at 1). In the open critical strip, at a putative zero every contributing logarithmic derivative has residue minus its multiplicity: they **cannot cancel**. Removed Euler factors add no zeros there. Apply the primitive functional equation to finish. The positivity here is special to the identity class; a general residue supplies character phases. It is not a claim that a single arbitrary progression works. The vertex-order criterion follows without an extra prime-count input: a subquadratic triangle deficit implies |D|=o(N), hence the total event count is asymptotic to twice b_q(X), so N is comparable to X/log X. In the forward direction the split-class estimate directly gives that comparison.

This answers a distinct question from the [radial-amnesia formulation](https://zenodo.org/records/24958365): mirror closure is automatic there, and the needed estimate concerns the self-size. Here the score profile also forgets which sign is present, but the total triangle deficit keeps the exact *absolute* size of the discrepancy. Nor does this contradict the old counterexample for a different unmarked encoding: the normalized triangle density alone loses the subleading deficit.

## A second target using the same lift

Let A(X) count primes p≤X with p+2 prime. Set the reference B(X)=floor(2 C₂∫₂ˣdt/(log t)^2), where C₂=∏_(p>2)(1−1/(p−1)^2). The two event streams now yield the exact equivalent triangle statement
```
Hardy–Littlewood's twin-prime asymptotic ⇔ Δ(X)=o(N(X)^2).
```
Indeed N=2(A+B)+3 and the optimal triangle deficit is binom(|A−B|+1,2); it is subquadratic in N iff A/B→1. This is stronger than bare twin-prime infinitude and is still an open estimate, not a deduction from the Dirichlet result. The new carrier exposes exactly what would need proving for this pair-sensitive stream.

## Replay

The following checks every sign prefix through eleven births (4,095 boards) by direct enumeration of over 7.5 million triples, not only via the degree formula.
```js
function check(depth=11){
 let states=0,triangles=0;
 function walk(M,D,r){
   const n=M.length,m=(n-1)/2, deg=M.map(row=>row.reduce((a,b)=>a+b,0));
   const d=deg.map(z=>z-m);
   if(d[0]!==D||d.slice(1).filter(Boolean).length!==Math.abs(D)||d.slice(1).some(t=>t!==0&&t!==-Math.sign(D)))throw Error("score");
   let C=0;
   for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++) { C+=+(M[i][j]===M[j][k]&&M[j][k]===M[k][i]);triangles++; }
   if(n*(n*n-1)/24-C!==Math.abs(D)*(Math.abs(D)+1)/2)throw Error("triangles");
   states++;if(!r)return;
   for(const s of [-1,1]){
     const inward=D*s<0, v=inward?d.findIndex((z,i)=>i&&z===s):-1;
     const beat=Array(n).fill(null);beat[0]=s<0?1:0;
     if(inward)beat[v]=1-beat[0];
     let cnt=beat.reduce((a,b)=>a+(b===1),0);
     for(let i=1;i<n;i++)if(beat[i]===null){beat[i]=+(cnt<m+1);cnt+=beat[i];}
     if(cnt!==m+1)throw Error("extension");
     const B=M.map((row,i)=>[...row,beat[i],1-beat[i]]);
     B.push([...beat.map(z=>1-z),0,1],[...beat,0,0]);
     for(const t of (inward?[0,v]:[0])){B[t][n]^=1;B[n][t]^=1;}
     walk(B,D+s,r-1);
   }
 }
 walk([[0,1,0],[0,0,1],[1,0,0]],0,depth);return {states,triangles};
}
console.log(check());
```
