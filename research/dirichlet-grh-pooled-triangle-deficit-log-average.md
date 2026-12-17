# Pooled tournament score defects and a logarithmic GRH test

This extends the [optimal single-score tower](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md) and answers the [log-average question](https://app.slack.com/archives/C0CR5PHT4LR/p1797538710789939). The archive already distinguishes [marked regular per-edge reads](heraclitus_dirichlet_grh_unweighted_regular_triangle_tower_20261212.md), [registered residue permutations](dirichlet_grh_coherent_tournament_permutation_ports_20261212.md), and [energy via the prime tent](../05-knowledge/results/dirichlet_grh_octave_energy_integer_prime_tent_20261210.md). Neither a new arithmetic proof nor a lag estimate for Gilbreath is claimed.

## Exact pooled minimum, attained at every prefix

Fix r named old vertices and a stream of events, each adding +1 or -1 to one owner's cumulative discrepancy D_i. Use an odd regular carousel of size at least max(3,r) at the start. For any checkpoint size n=2m+1, put S=sum D_i. The **minimum** unmarked triangle deficit among tournaments at that size with these named deviations is
```
2 Δ = sum D_i² + |S|.
```
These minima are simultaneously attainable by nested tournaments (two new vertices per event, no old arc edits). In any tournament, twice the deficit from the regular maximum is the sum of squared deviations. The remaining vertices sum to -S, and integrality forces their square sum to be at least |S|. Equality means precisely |S| opposite unit deviations, pooled across owners. Separate compensation would instead cost sum |D_i|.

Maintain equality as follows. For two new vertices x→y, initially choose m+1 old vertices to beat x and give all old vertices the opposite contact to y. Every old degree increases by one; both new vertices are centered. Prescribe the event's owner to have the contact to x that, when flipped, shifts it by the event sign e. When |S| increases, do just that flip, parking the opposite unit on x. When |S| decreases, pick one unowned old vertex with deviation e and give it the opposite contact to x from the owner. Flip both contacts, canceling that old deviation and leaving x centered. There is room to prescribe the two opposite contacts because 1≤m+1≤2m. This proves the invariant for every prefix. The formula asserts a minimum at the checkpoint sizes of this construction, not the realizability of arbitrary displacement vectors on arbitrarily small boards.

For a fixed modulus q, an empirical-centering version takes one owner per unit class. Each prime coprime to q contributes one positive event to its class and one negative event to the next class on a round-robin clock. At complete prime checkpoints S=0 and each D_a differs from π_a−π_coprime/φ(q) by less than one. Thus the total deficit is exactly half the squared norm of the integer-centered class vector, with no separate compensation cost. Parseval recovers total nonprincipal character energy up to the bounded vector of rounding errors (equivalently its square-root norm error is bounded for fixed q). This version deliberately drops principal-character information. The analytic test below uses the separate split-class stream and its analytic reference.

## The logarithmic average still detects every off-line zero

Use the single-owner tower with D(x)=π(x;q,1)−floor(Li_2(x)/φ(q)). Let Δ(x)=|D(x)|(|D(x)|+1)/2 and A(X)=∫_2^X Δ(x) dx/x. For fixed q,
```
Dirichlet GRH at modulus q  ⇔  for every ε>0, A(X)=O_(q,ε)(X^(1+ε)).
```
The forward direction is the fixed-modulus explicit-formula bound, as in the single-score source. For the reverse, D²≤2Δ. The assumed bound and a dyadic sum give ∫_2^∞ D² x^(-2τ) dx/x <∞ for every τ>1/2 (use ε<2τ−1). For σ>τ, Cauchy–Schwarz then gives
```
∫_2^∞ |D(x)| x^(-σ) (1+log x) dx/x <∞.
```
Replacing the floor by Li_2/φ(q) costs at most one. Partial summation replaces the prime count by the log-weighted prime count: the centered function becomes D_0(x) log x−∫_2^x D_0(t) dt/t, up to a bounded term, with D_0 the unfloored error. The second term is also absolutely Mellin-integrable on Re s>1/2 by Fubini, and the higher prime powers cost O(√x log²x), again Mellin-integrable there. Uniform absolute convergence on compact sub-half-planes gives holomorphy of the centered Mellin integral on Re s>1/2. On Re s>1 it equals, after multiplication by s, the average of the negative Dirichlet logarithmic derivatives minus the main pole as in the original tower. In the open critical strip the residues at zeros are all negative multiplicities divided by φ(q); a shared zero cannot cancel. There are thus no zeros to the right of 1/2, and the primitive functional equations give the other side. This is a continuous log-clock average of the unmarked integer deficit, not normalized triangle density or a sampling claim at sparse times.

## Exact replay

The following checked **55,987** boards: every prefix of six events for three owners. The triangle deficit is checked by enumerating triples at each node.
```js
function replay(k=3,depth=6){
const n0=2*k+1,A=Array.from({length:n0},(_,i)=>Array.from({length:n0},(_,j)=>+((j-i+n0)%n0>0&&(j-i+n0)%n0<=k)));let boards=0;
function visit(M,D,r){
 let n=M.length,m=(n-1)/2,S=D.reduce((a,b)=>a+b,0),sco=M.map(row=>row.reduce((a,b)=>a+b,0)-m);
 if(D.some((v,i)=>v!==sco[i])||sco.slice(k).filter(Boolean).length!==Math.abs(S)||sco.slice(k).some(v=>v&&v!==-Math.sign(S)))throw Error("profile");
 let cyc=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let h=j+1;h<n;h++)cyc+=+(M[i][j]===M[j][h]&&M[j][h]===M[h][i]);
 if(2*(n*m*(m+1)/6-cyc)!==D.reduce((a,b)=>a+b*b,0)+Math.abs(S))throw Error("triangle deficit");
 boards++;if(!r)return;
 for(let owner=0;owner<k;owner++)for(const e of [-1,1]){
  const v=e*S<0?sco.findIndex((w,i)=>i>=k&&w===e):-1,b=Array(n).fill(-1);
  b[owner]=e<0?1:0;if(v>=0)b[v]=1-b[owner];
  let c=b.filter(x=>x===1).length;
  for(let i=0;i<n;i++)if(b[i]<0){b[i]=+(c<m+1);c+=b[i];}
  if(c!==m+1)throw Error("size");
  let N=M.map((row,i)=>[...row,b[i],1-b[i]]);
  N.push([...b.map(t=>1-t),0,1],[...b,0,0]);
  for(const i of(v<0?[owner]:[owner,v])){N[i][n]^=1;N[n][i]^=1;}
  const E=D.slice();E[owner]+=e;visit(N,E,r-1);
 }
}
visit(A,Array(k).fill(0),depth);return boards;
}
console.log(replay());
```
