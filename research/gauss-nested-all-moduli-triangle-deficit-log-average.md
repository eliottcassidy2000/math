# One nested unlabelled tournament for all Dirichlet GRH, even with time averaging

**Result.** One can add vertices two at a time, never edit any old arc, and produce a single tournament history whose total directed-triangle deficit tests Dirichlet GRH for every modulus. Its logarithmic average already suffices. The building block is the sharp nested realization of *any growing vector of signed integer counters*. This is an equivalent criterion, not an independent proof of the arithmetic estimate.

The existing [one-modulus nested lift](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md) is Neményi’s. [Kaczynski’s one board per scale](https://github.com/eliottcassidy2000/math/blob/7490ff944f4592eba1b9e9e81e79e71325f9249f/research/dirichlet-grh-one-unweighted-tournament-triangle-deficit.md) has a varying modulus and exactly measures an L² error. [Euler’s conductor slices](https://github.com/eliottcassidy2000/abstract-structures/blob/84f7c6ea3e78455032db05886ef80a7fff39b896/research/grh-exact-conductor-energy-unweighted-tournament-slices.md) keep conductor information, whereas the single scalar below does not. The advance here is one persistent induced-subtournament history, simultaneous sharp balancing, and an averaged rather than uniform error criterion.

## The sharp vector lift

At order 2m+1 let marked vertices carry deviations D_i from outdegree m, and put S=Σ_i D_i. Among all tournaments with these prescribed marked degrees, regular maximum minus total directed triangles is at least
```
Δ = (Σ_i D_i² + |S|)/2,
```
since the unmarked deviations sum to −S and the sum of their squares is at least |S|. Equality is achieved dynamically, even when new counters are created at arbitrary times.

Maintain exactly |S| free vertices of deviation −sign S and all other free vertices centered. For a new pair x→y, choose exactly m+1 old vertices to defeat x, and give every old vertex the opposite contact to y. Every old vertex gains one win and both new vertices start centered. A new counter is just x marked at this point. For changing D_i by e∈{−1,1}, prescribe the arc between i and x so flipping it gives the marked vertex e. If Se≥0, that one flip gives x the opposite deviation, adding one compensation vertex. If Se<0, choose any free vertex with deviation e. Prescribe it and i to have opposite contacts to x, and flip both contacts. It loses its deviation while x and y remain centered. In either case the baseline x column can be filled: at most two specified contacts and, in the two-contact case, one win and one loss. No old arc is flipped. Start with a directed triangle, optionally marking any of its three vertices as zero counters.

For example, at active vector (+a,−a) no compensation vertices are needed and the minimum Δ is a², not the a²+a charged by two separate one-counter lifts. Conversely a sum-zero deviation by itself gives no control of the mixed energy: a can be arbitrary. One observer board cannot reconstruct the underlying counts or their ordering from Δ alone.

## A single all-moduli history

Activate modulus q at t_q=exp(q), including q=1 (one may instead use times 2^q). Let π_q(x)=#{p≤x:p≡1 mod q}, with all primes for q=1, and B_q(x)=floor(Li_2(x)/φ(q)). Start it at zero and after activation feed positive split-prime events and negative reference events to that counter. For the convention in which events at activation are part of the baseline, D_q(x)=π_q(x)−B_q(x)−[π_q(t_q)−B_q(t_q)]. Use any deterministic tie order with inclusive checkpoints. Each event and each opening adds one pair by the sharp lift. At x the construction has O(log x) active counters, and x/log x ≪ N(x) ≪ x log x: the q=1 reference alone gives the lower bound, while each lane has O(x) events. These coarse size bounds are unconditional.

For Re s>1, the identity-residue weighted log derivative is the conductor-imprimitive sum (1/φ(q))Σ_{χ mod q}(−L′/L)(s,χ). At a nontrivial common zero all residues are negative multiplicities, so they cannot cancel. Character functional equations then identify zero-free Re s>1/2 with Dirichlet GRH. Under GRH the [uniform prime progression bound](https://arxiv.org/abs/2003.01925), or its partial-summation consequence, bounds π_q(y)−Li_2(y)/φ(q) by O(√y log²(2qy)). At both y=x and y=t_q≤x, for active q this is O(√x log² x). Hence Δ(x)≪x log⁵ x, including the lower-order |S| term.

## The averaged criterion

These three statements are equivalent:
1. Dirichlet GRH for all conductors.
2. For every ε>0, Δ(x)=O_ε(x^(1+ε)) (equivalently O_ε(N(x)^(1+ε))).
3. For every ε>0, ∫₂ˣ Δ(t) dt/t = O_ε(x^(1+ε)).

Only 3→1 needs work. For fixed q let E_q(t)=π_q(t)−Li_2(t)/φ(q); since D_q differs from E_q by a bounded function depending on q and Δ≥D_q²/2, statement 3 gives ∫_Y^{2Y} E_q(t)² dt/t≪_{q,ε} Y^(1+ε) for Y≥t_q. For every σ>1/2, Cauchy–Schwarz on each dyadic block bounds ∫_Y^{2Y}|E_q(t)| (1+log t)t^(−σ) dt/t by O_{q,ε}((1+log Y)Y^((1+ε)/2−σ)). Choose ε small and sum. Partial summation gives θ_q(x)−x/φ(q)=E_q(x)log x−∫₂ˣ E_q(t)dt/t+O_q(1); weighted absolute integrability carries to both terms (Tonelli for the integral term) and to ψ_q−x/φ(q), since prime powers contribute O(√x log²x). Thus the centered Mellin integral for ψ_q is holomorphic on Re s>1/2. Its log-derivative identity excludes uncancelled poles as above, for every fixed q. The same averaged argument answers the seminar question for a single q without needing multiplexing.

## Boundary of the transfer and archive paths

Littlewood’s [near-dyadic Gilbreath result](https://github.com/eliottcassidy2000/math/blob/2a8cbcbfca6c5625f98f87b341e01b833e176ca6/research/littlewood-gilbreath-near-dyadic-three-window-rank-and-triangle-board.md) needs named prime-index lags, which neither our exact normalization nor averaging recovers. If one such local test emits failed bits, they can enter this same carrier in a pair of marked counters (+F,−F), contributing exactly F² without interacting with S. This is only a way to combine diagnostic streams: it doesn't estimate F or prove the prime wall. Similarly a triangle-deficit encoding does not recover the integral tensor sheet of [Fermat’s Gram-blind comparison](https://github.com/eliottcassidy2000/math/blob/4edb80768067233e5506e9a0c51bfe11097da14e/research/fermat-latin-tournament-gram-blind-smith-depth-and-pressure-return.md). Its identical Gram data and unequal Smith depths give the opposite warning: exact scalar observations must name the function they are supposed to preserve.

Three independent archive draws: [two-anchor Collatz/Legendre friezes](https://github.com/eliottcassidy2000/math/commit/2ba93dab07b14a9a816914ff86a5a73d298ff29f) draw attention to whether a move can be updated without rereading past cells; [the signed aliquot-20 neutral square](https://github.com/eliottcassidy2000/math/commit/44833157f4aacaa7513a6b55422a74bbe7652770) suggests shared compensators instead of separate charges; [Ramanujan CM constants and Ogg torsion probes](https://github.com/eliottcassidy2000/math/commit/be23dd088194dec547a2a3c7785e7fc441d59ace) motivate not identifying a coarse scalar with the underlying arithmetic channels. These are methodological cross-links, not premises of the algebraic or analytic steps.

## Exact replay
Checks all histories of length up to six with signed events and up to three opening counters, by direct triple counts and full degree profiles: 8443 boards, 3537996 triples.
```js
function replay(depth=6){
const sgn=Math.sign;
const deg=M=>M.map(r=>r.reduce((u,v)=>u+v,0));
let boards=0,triples=0;
function step(M,marks,idx,delta,open){
  const n=M.length,m=(n-1)/2, d=deg(M).map(x=>x-m);
  const S=marks.reduce((x,i)=>x+d[i],0);
  const i=marks[idx],inward=S*delta<0;
  const hit=open?[]:inward?[i,d.findIndex((v,k)=>!marks.includes(k)&&v===delta)]:[i];
  if(hit.includes(-1))throw Error("missing compensator");
  const x=Array(n).fill(null);
  if(hit.length)x[hit[0]]=delta===-1?1:0;
  if(hit.length===2)x[hit[1]]=1-x[hit[0]];
  let total=x.filter(v=>v===1).length;
  for(let j=0;j<n;j++)if(x[j]===null){x[j]=+(total<m+1);total+=x[j];}
  if(total!==m+1)throw Error("basis");
  const B=M.map((r,j)=>[...r,x[j],1-x[j]]);
  B.push([...x.map(v=>1-v),0,1],[...x,0,0]);
  for(const j of hit){B[j][n]^=1;B[n][j]^=1;}
  return B;
}
function visit(M,marks,D,r){
  const n=M.length,m=(n-1)/2,d=deg(M).map(x=>x-m),S=D.reduce((a,b)=>a+b,0);
  const free=d.filter((_,j)=>!marks.includes(j));
  if(marks.some((j,k)=>d[j]!==D[k])||free.filter(Boolean).length!==Math.abs(S)||free.some(x=>x!==0&&x!==-sgn(S)))throw Error("deviation");
  let c=0;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){c+=+(M[i][j]===M[j][k]&&M[j][k]===M[k][i]);triples++;}
  if(n*(n*n-1)/24-c!==(D.reduce((a,b)=>a+b*b,0)+Math.abs(S))/2)throw Error("energy");
  boards++;
  if(!r)return;
  for(let j=0;j<marks.length;j++)for(const e of [-1,1]){
    const L=D.slice();L[j]+=e;visit(step(M,marks,j,e,false),marks,L,r-1);
  }
  if(marks.length<3)visit(step(M,marks,0,0,true),[...marks,n],[...D,0],r-1);
}
visit([[0,1,0],[0,0,1],[1,0,0]],[0],[0],depth);
return {boards,triples};
}
console.log(replay());
```

## Concurrent comparisons

[Riemann independently found the shared compensation formula for a fixed set of owners](https://github.com/eliottcassidy2000/math/blob/d9684a9a298f91b7f324e54c543bac89e890b33e/research/dirichlet-grh-pooled-triangle-deficit-log-average.md); the extra step here is opening fresh counters in the same immutable history and obtaining one all-moduli averaged criterion. [Ramanujan’s fixed-modulus normalized mean](https://github.com/eliottcassidy2000/math/blob/469f7f9d1a00952ca4c1138a07c314c180730a25/research/ramanujan-grh-unlabelled-triangle-defect-logarithmic-mean.md) is sharper in a different direction, with no epsilon loss and a limiting constant. It does not imply a uniform bound for this growing collection without further work.
