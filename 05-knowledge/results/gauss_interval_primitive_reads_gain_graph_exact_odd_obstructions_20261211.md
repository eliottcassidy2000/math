# Interval products give a sharp gain-graph model of odd primitive obstructions

[Riemann's arbitrary-output hyperplane criterion](https://github.com/eliottcassidy2000/math/commit/c3b368fa7600c81306fa755aebacf6c658999642) exhibits a genuinely cubic obstruction with seven distinct squarefree polynomial outputs. With **interval-products** of an ordered factor bank there is an exact graph model. It gives six reads for the cubic obstruction, the sharp minimum for every odd prime ℓ in the interval class, and a construction selecting any finite list of obstructing primes without duplicate factor rows.

Take distinct monic linear factors U_1,...,U_k in F_p[x]. For some distinct intervals read

    F_ij = c_ij U_(i+1) ... U_j,   0≤i<j≤k,  c_ij≠0.

At an odd prime ℓ|p−1 let a_ij be the discrete log of c_ij modulo ℓ. If z_i is the factor label mod ℓ, let S_i=z_1+...+z_i and S_0=0. This is a bijection. The allowed assignments are exactly those satisfying, at every edge ij,

    S_j − S_i + a_ij ≠ 0.

Thus each read is one edge of a simple graph on prefix vertices with an additive gain. Every constant-edge-offset list is attainable by choosing the c_ij. With zero gains the local survival factor is the chromatic polynomial evaluated at ℓ, divided by ℓ^(k+1). With general gains inclusion–exclusion is exact:

    β_ℓ = sum_(edge sets A with every oriented cycle sum zero)
               (−1)^|A| ℓ^(components(A)−(k+1)).

Indeed requiring equality on A is consistent precisely when each closed walk has zero signed gain, and leaves one free potential per component before fixing S_0. This retains a marked cycle test, not just vertex degrees.

## Sharp minimum, including the equality case

An ℓ-obstruction requires at least binom(ℓ+1,2) distinct intervals. With fewer, every nonempty subgraph has a vertex of degree at most ℓ−1: a subgraph of minimum degree ℓ would have at least ℓ+1 vertices and at least binom(ℓ+1,2) edges. Greedy coloring in reverse deletion order succeeds, since each earlier neighbor forbids only one color. At equality the only possible obstructing graph is a clique K_(ℓ+1), with any other vertices isolated.

Moreover at equality the gains must be balanced. If every triangle is balanced, vertex translations turn all gains to zero and the clique is not ℓ-colorable. Otherwise pick an unbalanced triangle on A,B,C. Give A and B values whose forbidden colors at C agree. Their edge is then satisfied precisely because the triangle is unbalanced. Greedily color the ℓ−2 other vertices before C, and color C last: its ℓ neighbors forbid at most ℓ−1 distinct colors. This gives a complete obstruction classification at the threshold, and uses no assumption that ℓ is a fixed small number.

For ℓ=3, use U,V,W and only the six consecutive products U,V,W,UV,VW,UVW, with coefficients chosen below. The missing UW read in the seven-test cube is genuinely unnecessary.

## Prescribe any finite obstruction palette

Given a nonempty finite set L of odd primes put k=max L and use every interval (the complete prefix graph). For every odd ℓ|p−1 choose the offset a_ij as follows:

- For ℓ in L, or ℓ>k, choose zero.
- For ℓ≤k outside L, choose 1−(j−i).

At each ℓ in L the complete graph has too many vertices. At ℓ≤k outside L the assignment z_i=1 has output symbol 1 on every edge, since the assigned offsets undo the interval lengths. At ℓ>k the same assignment works without any offset. To make the quadratic test consistent, require the log of c_ij modulo two to be 1−(j−i); then all factors nonsquare implies that every marked output is nonsquare. These binary and odd congruences on each coefficient log combine by CRT modulo the radical of p−1. For singleton intervals the log can be taken zero, so those factors themselves are explicitly required primitive.

Choosing U_i=x+i yields, for all sufficiently large primes, any fixed specified carrier pattern on the k translated clocks at the same time, whenever the obstruction palette permits it. For large p their quadratic branch places other than the deliberately shared output factors are distinct, since the fixed offsets 0, ±i and ±i/sqrt(2) in the geometric branch coordinates have distinct differences from the nonzero integer shifts; finitely many reductions may be discarded (the i in these offsets denotes sqrt(−1)). The sign requirements on the extra products follow from the input signs by construction. Apply the arbitrary-output moving-input theorem. The existence condition is now exactly that no ℓ in L divides p−1, for all sufficiently large p. This uses p-dependent coefficients and inputs, not fixed-integer Artin. For example, choosing L={5} gives a 15-read bank whose only obstruction is at 5, even when 3 divides p−1.

## Replay

Exhausted all 729 gain assignments on K4 over F3: exactly 27 obstructed, all and only the balanced gains. Checked 230 deletion and single-gain witnesses across clique sizes at ℓ=3,5,7,11.

```js
console.log((()=>{
function clique(q){const E=[];for(let i=0;i<=q;i++)for(let j=i+1;j<=q;j++)E.push([i,j]);return E;}
function model(q,E,a,countAll=false){
 const m=x=>(x%q+q)%q,w=[0];let count=0;
 function go(v){if(v===q+1){count++;return}for(let z=0;z<q;z++)if(E.every(([i,j],k)=>j!==v||m(z-w[i]+a[k])!==0)){w[v]=z;go(v+1);if(count&&!countAll)return;}}go(1);return count;
}
let cubic=0,cubicBad=0,breaks=0;
const E3=clique(3);
for(let z=0;z<3**E3.length;z++){
  let a=E3.map((_,i)=>Math.floor(z/3**i)%3),pot=[0,...a.slice(0,3)],balanced=E3.every(([i,j],k)=>(a[k]-pot[j]+pot[i])%3===0);
  const n=model(3,E3,a,true);if((n===0)!==balanced)throw Error("cubic boundary");cubic++;if(!n)cubicBad++;
}
for(const q of [3,5,7,11]) {
 const E=clique(q),zero=E.map(()=>0),repair=E.map(([i,j])=>1-(j-i));
 const allowed=(E,a,w)=>E.every(([i,j],k)=>(w[j]-w[i]+a[k])%q!==0);
 for(let k=0;k<E.length;k++){
   const [i,j]=E[k],w=Array(q+1).fill(-1);w[i]=w[j]=0;let z=0;for(let x=0;x<w.length;x++)if(w[x]===-1)w[x]=++z;
   let a=zero.slice();a[k]=1;if(!allowed(E,a,w))throw Error("one-edge gain");breaks++;
   if(!allowed(E.filter((_,i)=>i!==k),zero.slice(1),w))throw Error("one-edge deletion");breaks++;
 }
 if(!allowed(E,repair,Array.from({length:q+1},(_,i)=>i)))throw Error("non-target ones");
}
return {cubic,cubicBad,breaks};})())
```
