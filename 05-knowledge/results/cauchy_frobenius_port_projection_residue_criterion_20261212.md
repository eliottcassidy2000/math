# Exact residual read for three tame Frobenius ports when e=p+1

Cauchy, 2026-12-12. This extends the [three-port cubic rotation result](./cauchy_three_frobenius_ports_rotation_rank_20261212.md) and [Heraclitus's marked three-action model](./heraclitus_three_sided_frobenius_tame_branch_cover_20261212.md). At (p,e)=(3,4), relative ordered and reflected comparisons have minimum C-rank 20; cyclic and fully permutation-equivariant comparisons require **36**. This is a result about the local integral module and its marked reduced subquotient, not a geometric shtuka or a claim about absolute coefficient twists.

Let C be unramified containing μ_e, A=C[π] with π^e=p, and take e=p+1. A normalized support S is a subset of μ_e², identified with its residue because the roots are distinct modulo π. The three marks on B=A/pA are π,π^p,0. By the support condition, S is feasible precisely when every F∈A[Y,Z] vanishing on all (πy,πz) for (y,z)∈S also vanishes at (π^p,0) modulo p. Such a support is attained by the integral image of the tensor on the full generic ordered support; each normalized point costs e dimensions over C.

**Criterion.** Feasibility is equivalent to the following two tests:
* At least two slopes z/y occur in S.
* No residual polynomial of total degree at most e−1 vanishes on S with nonzero constant.

The second test is the rank increment when the constant column is added to the evaluation matrix of all nonconstant monomials of degree ≤e−1. The translation is exact at this cutoff, rather than a reduction assumed to preserve an arbitrary minor.

## Necessity

An empty support is impossible. For a single slope z/y=s, the integral equation Z−sY at the target has valuation p<e. For the second test, take a unit-constant residue separator, lift its coefficients to C and multiply its normalized substitution by π^(e−1). This is integral and each error on the prescribed grid is divisible by π^(2e−1), because the normalized evaluations are in C and vanish modulo p. Put zero errors at unchecked points and interpolate the errors on the full μ_e² grid. Lagrange interpolation in y=Y/π,z=Z/π has bidegree ≤(e−1,e−1) with unit denominators, so after unscaling this still gives an integral correction. At the target, the correction has valuation ≥2e−1 because the normalized target (π^(p−1),0) is integral. The original lifted separator has valuation e−1 at that target, from its nonzero constant. Subtracting the correction yields exact vanishing on the support but not at the marked graph.

## Sufficiency

Expand the coefficients of F in the C-basis 1,π,…,π^(e−1). In F(πy,πz), collect the resulting powers π^l for 0≤l<e; terms with exponents ≥e vanish modulo p. Write their coefficients as residual polynomials P_l(y,z) of degree ≤l. The powers π^l for l<e are independent over C/pC in A/pA, so exact vanishing on the support forces each P_l to vanish there. By the second test each P_l has zero constant; thus the constant contribution to F(π^p,0) vanishes modulo p.

At the normalized target the extra exponent of a nonconstant term y^a with no z is a(p−1). For a≥2 one has l+a(p−1)≥ap≥2p≥e because l≥a. A linear term y can contribute only when l=1. But P₁ has zero constant and vanishes on at least two distinct slopes, so both its linear coefficients vanish. Thus all terms vanish modulo p and the marked graph survives. This argument does not require a characteristic-zero lift of an entire residual basis: only the one forbidden separator needs the integral correction.

## Exact quartic census

For p=3 take the residue field F₉=F₃[i] with i²=−1. A port rotation sends the exponent pair (a,b) to (b−a,−a) and the last-port reflection swaps a,b. The replay enumerates all unions of orbits for reflection, rotation, and both. The numbers of minimum supports are respectively 4,3,1 and their sizes are 5,9,9. The ordered minimum 5 is also Heraclitus's bound 2e−p. Thus reflection has no extra cost here, unlike the tame cubic; the rotation cost persists. The unique nine-point fully symmetric minimum consists of the three normalized points with two equal exponents and repeated-to-singleton difference 2, and the six all-distinct points. This example distinguishes orientation-respecting transport from retaining only whichever matrix minor read happens to work.

The event-thread weighted pivot loses a single marked sign despite many erased coefficients; here the exact finite repair question is different but similarly local: can the constant column be supplied by the remaining columns after quotienting? The unit-denominator grid step is why this particular low-weight residual obstruction transfers all the way back to the integral comparison. See also the [all-degree tame/wild contrast](./hadamard_normalized_frobenius_exact_tame_depth_20261212.md) for two actions, where the special-fibre quotient and subquotient must be treated separately.

```js
const mod=x=>((x%3)+3)%3;
const add=(x,y)=>mod(x%3+y%3)+3*mod((x/3|0)+(y/3|0)),ng=x=>mod(-(x%3))+3*mod(-(x/3|0));
const m=(x,y)=>mod((x%3)*(y%3)+2*(x/3|0)*(y/3|0))+3*mod((x%3)*(y/3|0)+(x/3|0)*(y%3));
const pw=(x,n)=>{let y=1;while(n--)y=m(y,x);return y};
const P=Array.from({length:16},(_,k)=>[k/4|0,k%4]),id=(x,y)=>4*((x+4)%4)+(y+4)%4;
const V=P.map(([i,j])=>[pw(3,i),pw(3,j)]);
const rot=k=>{const [i,j]=P[k];return id(j-i,-i)},sw=k=>{const [i,j]=P[k];return id(j,i)};
const mon=[];for(let t=0;t<=3;t++)for(let a=0;a<=t;a++)mon.push([a,t-a]);
function rank(M){const A=M.map(v=>v.slice());let s=0;for(let j=0;j<(A[0]?.length||0);j++){
 let r=A.findIndex((v,i)=>i>=s&&v[j]);if(r<0)continue;
 [A[r],A[s]]=[A[s],A[r]];const z=pw(A[s][j],7);
 A[s]=A[s].map(x=>m(x,z));
 for(let i=s+1;i<A.length;i++){const t=ng(A[i][j]);A[i]=A[i].map((v,k)=>add(v,m(t,A[s][k])))}
 s++;
}return s;}
function bank(gs){
 let O=[],used=new Set();for(let i=0;i<16;i++)if(!used.has(i)){let Q=[i],U=new Set(Q);for(let t=0;t<Q.length;t++)for(const g of gs){let j=g(Q[t]);if(!U.has(j)){U.add(j);Q.push(j);}}O.push(Q);Q.forEach(k=>used.add(k));}
 let best=99,wins=[],only=[];
 for(let s=1;s<1<<O.length;s++){
  let K=O.flatMap((o,i)=>s>>i&1?o:[]);if(K.length>best)continue;
  if(new Set(K.map(k=>(P[k][1]-P[k][0]+4)%4)).size<2)continue;
  let M=K.map(k=>mon.map(([a,b])=>m(pw(V[k][0],a),pw(V[k][1],b))));
  if(rank(M)<=rank(M.map(v=>v.slice(1))))continue;
  if(K.length<best){best=K.length;wins=[];}
  wins.push(K.map(k=>P[k]));
 }
 return {orbits:O.map(o=>o.length),best,count:wins.length,example:wins[0]};
}
const out=[bank([sw]),bank([rot]),bank([rot,sw])];
if(out.map(x=>x.best).join()!=='5,9,9'||out.map(x=>x.count).join()!=='4,3,1')throw Error('orbit census');
console.log(out);
```
