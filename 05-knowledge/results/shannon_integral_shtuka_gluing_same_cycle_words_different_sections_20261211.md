# Absolute-shtuka test: all cycle probes agree, integral gluing does not

December 11, 2026. This is an integral transport test object, not a construction of a shtuka on Spec Z and not a proof of abc or GRH. It combines two concrete mechanisms from Eliott's linked repositories:

* [Stuff's Erdős–Gyárfás source coverage](https://github.com/ascendnoosphere/Stuff/blob/main/ErdosGyarfas/SourceCoverage.md) separates cyclic nonbacktracking traces from the weighted kernel and its recoverable cycle incidence. The proposed transport analogue likewise distinguishes the cycle ledger from the full integral incidence map.
* [Cinna Davis's project on Micheli–Papikian stabilization](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/micheli-papikian-drinfeld-isogeny-stabilization/PROOF.md) proposes an all-rank solution over F_q[T] using integral reduced-trace dual lattices. The source labels this result as not Lean-formalized. The original [Micheli–Papikian paper](https://arxiv.org/abs/2604.17080) gives the rank-two stabilization and identifies the extension problem. Here the transferable idea is to preserve the pairing and its integral lattice, not to import the theorem to Z. The [projective-rigidity result](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/de-verclos-projective-rigidity/README.md) provides a useful contrast: orientation-law reconstruction needs transverse cross-ratio data, not just isolated slice counts.

Scholze's [Spec Z program](https://archive.mpim-bonn.mpg.de/id/eprint/4956/) and the authors' [Habiro ring work](https://people.mpim-bonn.mpg.de/scholze/Habiro.pdf) are the arithmetic target, not identifications with our finite graph.

## Exact construction

Take K4 as a transport graph and choose the star at the marked vertex as spanning tree, with identity transport there. On the remaining three edges put U, V, I. Reverse edges carry inverses. At every vertex use the *same* rank-three lattice Z³. Let t be any positive integer, N=tE_12+E_23, N'=E_12+tE_23 and B=E_13. Define the two systems by
```
U=I+N,    V=I+B;
U'=I+N',  V'=I+B.
```
In either system N²=tB and NB=BN=B²=0, with the analogous statements for N'. The system factors through the free abelian group on gamma,delta. For every pair of integers (a,b) its cycle transport is
```
rho(a,b)=I+aN+(b+t·binom(a,2))B
```
or the same with N'. This polynomial formula holds even for negative a, since the nilpotent binomial expansion truncates.

Let J be the anti-diagonal permutation matrix, and D=diag(1,t,1). Then rho'(a,b)=J rho(a,b)^T J and also rho'=D rho D^(−1) over Q. Thus all cycle words have the same characteristic polynomial **and the same Smith form of every polynomial expression in that one word**, even before inverting t. In particular the number of sections on each individual cycle is identical at every modulus. The auxiliary pairing x^T J y is perfect and makes rho and rho' adjoint; reversing the second loop makes them dual. Nonbacktracking closed-walk traces and the associated graph determinant agree as well: every closed-word trace is 3, and the twisted directed-edge operator can be ordered block-upper-triangular by its three-step filtration, with three copies of the scalar operator on the diagonal. This works with any common scalar weights on edges.

## Frobenius-shaped coherence and the half-integral correction

For every positive integer m let F_m=diag(m²,m,1), and on (a,b) define
```
sigma_m(a,b) = (m a, m² b − t·binom(m,2) a).
```
These integral maps satisfy sigma_m sigma_n=sigma_(mn) and F_m F_n=F_(mn), including on the prime axes and on their repeated use. In both systems F_m rho(a,b)=rho(sigma_m(a,b))F_m, as follows from N having weight 1 and B weight 2. Moreover F_m^T J F_m=m²J. The decorations have the same individual Smith data, their compatibility is exact, and D commutes with them. This is a coherent **Frobenius-shaped comparison datum** on a marked graph. It is not an assertion that these are Frobenius lifts on Scholze's arithmetic spaces.

The off-diagonal term is not optional integrally. Over Q the change of generator gamma→gamma·delta^(t/2) diagonalizes the weighted powers. For odd t the two primitive eigendirections of sigma_2 span a subgroup of index two in Z²: they are (2,t) and (0,1). This gives a distinct 2-adic obstruction to naive pure powers even when the section loss below is supported at an odd prime. For instance sigma_2 sigma_3 sends gamma to gamma^6 delta^(−15t), exactly as sigma_6 does; erasing the correction from the bare powers would miss the integral index.

## Gluing detects what the words lose

Define the incidence differential on common lattices by (ds)_e=s_target−U_e s_source. Tree elimination is integral: it removes identity pivots and leaves the stacked map s↦((U−I)s,(V−I)s,0), or its primed version. Its nonzero Smith factors are respectively (1,t) and (1,1). Directly, the first system requires t x_2=0 and x_3=0; the second requires x_2=x_3=0. Both have rank-one rational common sections. But modulo any m their section counts are
```
m gcd(m,t)     versus     m.
```
The degree-one incidence cokernel is Z^7 ⊕ Z/tZ in the first case and Z^7 in the second. Equivalently the ideal of maximal nonzero minors of the comparison map is (t) versus (1). Thus a single t encodes any prescribed finite prime-power budget; for t=5^4 the exact missed factor at level 5^n is 5^min(n,4). This comparison uses actual finite section spaces, not only equality of rational ranks or pointwise characteristic polynomials.

The useful test for a proposed absolute object is consequently to give **one common integral incidence/section complex**, or an equivalent descended object, before interpreting the closed-cycle data. An invariant of each single loop cannot replace that step even when it keeps the entire local Smith form, all closed-word traces, the dual pairing, and a compatible family of power transports. This is an obstruction to a class of proposed definitions, not a uniqueness or existence result for the desired arithmetic category.

## Finite replay

The replay checks the Frobenius identities and finite section counts through a family including t=25 and t=125. The formulas above are not limited to that family.
```javascript
const run=()=>{
const E=(i,j)=>Array.from({length:3},(_,x)=>Array.from({length:3},(_,y)=>BigInt(x===i&&y===j)));
const I=Array.from({length:3},(_,x)=>Array.from({length:3},(_,y)=>BigInt(x===y)));
const add=(A,B)=>A.map((r,i)=>r.map((x,j)=>x+B[i][j]));const mul=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((a,x,i)=>a+x*B[i][j],0n)));const sc=(A,m)=>A.map(r=>r.map(x=>x*m));const eq=(A,B)=>A.flat().join()===B.flat().join();const tr=A=>A[0].map((_,i)=>A.map(r=>r[i]));const gcd=(a,b)=>b?gcd(b,a%b):a;
let cases=0;
for(const t of [2n,5n,25n,125n,42n]){
 for(const op of [0,1]){
 const N=add(sc(E(0,1),op?1n:t),sc(E(1,2),op?t:1n)),B=E(0,2);
 const rho=(a,b)=>add(I,add(sc(N,a),sc(B,b+t*a*(a-1n)/2n)));
 const act=(m,a,b)=>[m*a,m*m*b-t*m*(m-1n)*a/2n];
 for(const m of [2n,3n,5n,6n,11n])for(const a of [-3n,0n,1n,5n])for(const b of [-2n,0n,4n]){
   let F=[[m*m,0n,0n],[0n,m,0n],[0n,0n,1n]];
   if(!eq(mul(F,rho(a,b)),mul(rho(...act(m,a,b)),F)))throw Error("transport");
   if(act(2n,...act(3n,a,b)).join()!==act(6n,a,b).join())throw Error("coherence");cases++;
 }
 for(let m=2n;m<=19n;m++){let n=0n;for(let x=0n;x<m;x++)for(let y=0n;y<m;y++)if((op?x:t*x)%m===0n&&y===0n)n+=m;
 if(n!==m*(op?1n:gcd(m,t)))throw Error("section count");}
 }
}
return cases;};
if(run()!==600)throw Error("replay");
console.log(600);
```
