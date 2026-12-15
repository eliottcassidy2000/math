# The square-zero row hidden by simultaneous cyclotomic truncation

[Euler’s Lean crosswalk](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6228279870c0761f81d35242af7377e3027a5215/sources/project11-truncated-point-versus-cyclotomic-overlap.md) separates honest integer-point congruence from a nilpotent Fourier overlap. There is a further exact distinction: **even keeping the whole seam when truncating both charts does not reconstruct the truncated global row**. The missing row has a canonical lift test and a dual read.

## One step: the last digit of a monic quotient

For p prime and j≥1 put m=p^(j−1), A=T^m−1, B=1+T^m+⋯+T^((p−1)m), R=Z_p[T]/(AB), L=Z_p[T]/A, O=Z_p[T]/B and K=F_p[ε]/ε^m with ε=T−1. The [integral pullback](https://github.com/eliottcassidy2000/math/blob/041a117f55ff906d241c3b94489d78a0f92c9415/research/project11-repeated-prime-cyclotomic-seams-and-sharp-precision.md) gives 0→R→L⊕O→K→0. After reduction mod p^n with n≥1 there is an exact square-zero extension

    0 → K → R/p^n → (L/p^n) ×_K (O/p^n) → 0.

The left map sends h to η_n h(T), where η_n=p^(n−1)B modulo p^n. It is the connecting map from K[p^n]. One can also see it entirely by monic division. Write a global polynomial F uniquely as V+B W where deg V<(p−1)m and deg W<m. The primitive chart sees V; the old chart sees U=(V mod A)+p W. Thus the two charts modulo p^n recover W only modulo p^(n−1). Conversely any truncated compatible pair lifts: choose representatives U,V; agreement mod K says their difference U−(V mod A) is divisible by p. Precisely the last m coefficients of W, one p-digit each, are free. Multiplication by B repeats a representative h of degree<m in p blocks, proving injectivity of the hidden row. Since B²=pB in R, η_n²=0; pη_n and Aη_n are also zero.

This extension is nonsplit as rings except for p=2,j=1,n=1. For n≥2 a section would send the class of T to T+η_n h. The quotient relation p^(n−1)B(T)=0 would still evaluate to η_n there, because the correction is multiplied by pη_n=0. For n=1 the quotient is F_p[ε]/ε^((p−1)m) while the source is F_p[ε]/ε^(pm). If (p−1)m>1, every lift of ε has a unit linear term, so its ((p−1)m)-th power is nonzero in the source. If (p−1)m=1 the constants do supply a section. The kernels at depths n and n+1 are both K, but their transition is zero, because η_(n+1) reduces to zero mod p^n. The integral pullback is recovered in the inverse limit without asserting that its finite reductions are pullbacks.

## The asymmetric repair and its dual

If two global candidates agree on both charts mod p^n, their differences are p^n u in L and p^n v in O. Their hidden-coordinate difference in K is exactly `(u mod K)−(v mod K)`, as follows by dividing the old-chart formula for W. Measuring the old chart to p^(n+r) and primitive to π^(e n+s), where e=(p−1)m and r,s≥0, leaves these possible hidden differences:

    K       if r=0;
    ε^s K   if r≥1,

with ε^sK=0 for s≥m. In fact the divided old quotient can be arbitrary when r=0, and is zero on K otherwise. The divided primitive quotient lies in π^sO, with image ε^sK. Every such pair of quotients occurs: the undivided pair of differences is already zero on K and therefore lifts integrally. This locates the remaining m−s uncertain coefficients. Both depths matter: knowing the entire primitive block cannot replace the one extra old p-digit.

Under the cyclic coefficient dot product, η_n h paired with g is p^(n−1) times the dot product of their seam coefficients after taking h and g mod (p,A). This follows because the p repeated blocks of B sum the coefficients of g over each exponent class mod m. Thus the hidden ideal pairs perfectly with K, and its annihilator in R/p^n is exactly (p,A). If the presentation exposes multiplication by ε on the hidden module, a single fixed row α(h)=[ε^(m−1)]h, applied after each of the named shifts ε^i for 0≤i<m, gives all Hasse coefficients in reverse order. The chain has length m; one reusable endpoint row does not make the m observed scalars free. Point evaluations without those translates cannot supply the comparison.

## Whole repeated-prime tower: all hidden products still vanish

Let R_a be the full cyclic coefficient ring of order p^a and O_all its product of primitive rings. Use the preceding [reverse polynomial basis and Smith computation](https://github.com/eliottcassidy2000/math/blob/041a117f55ff906d241c3b94489d78a0f92c9415/research/project11-repeated-prime-cyclotomic-seams-and-sharp-precision.md). Write m_i=∏_(l>i)Φ_(p^l)(T), and e_i=φ(p^i) with e₀=1. The sublattice J_n of rows whose components all vanish mod p^n has basis

    p^max(0,n−(a−i)) T^k m_i,       0≤k<e_i (0≤i≤a).

This follows by dividing the block-column factors in the Fourier comparison and observing that the resulting integral map is unimodular. Thus the hidden row group J_n/p^nR_a is ⊕_i (Z/p^min(n,a−i))^(e_i), also obtained as (O_all/R_a)[p^n]. But its **ring** structure contains extra information: every product of two hidden elements is zero. In fact for i≤k, m_i m_k=p^(a−k)m_i, checked on every rational block and hence in R_a. In a product of two indicated basis terms the exponent contributed by the k-term plus a−k is already at least n. Therefore the whole hidden ideal squares to zero, even when n<a and some generators are not visibly multiplied by p in the coefficient frame.

In this basis the transition from n+1 to n is ordinary reduction on the i-block if n<a−i; from n=a−i onward it is multiplication by p on the fixed exponent group. In particular the inverse system is pro-zero with every a-step map zero, although individual finite kernels can grow before stabilizing. The full extension is again nonsplit for n≥2: p^(n−1)Φ_(p^a)(T) is a nonzero hidden element and a quotient relation. If a≥2 the derivative Φ_(p^a)′ is divisible by p, so altering T by any square-zero hidden element cannot remove that relation upstairs; the a=1 argument is the one-step case. At n=1 the image is the primitive residue ring F_p[ε]/ε^e, e=p^(a−1)(p−1), and the same leading-term argument applies.

Finally if C is the conductor of the full tower, the annihilator of J_n/p^n R_a under the perfect mod-p^n coefficient pairing is (C+p^n R_a)/p^n R_a. Indeed J_n=R_a∩p^n O_all and the dual of that intersection is R_a+p^(−n)C (by the elementary lattice duality of intersection and sum). This yields the exact marked dual quotient R_a/(C+p^n R_a), rather than only its cardinality.

## Source scope and archive draws

The pinned M04007 and M32461 comparisons do not supply a cyclic presentation, the divided quotient pair, or this nilpotent operator. This is the exact conditional test proposed by the crosswalk, not an identification of a hidden Lean definition.

- [Transitive tournaments with logarithmic colored torsion](https://github.com/eliottcassidy2000/math/blob/e859af322b7659fc4a8816b3400c09cfd8364534/research/transitive_tournament_logarithmic_colored_gluing_torsion_20261214.md): Hamilton count misses a square-zero layer. Here two ordinary truncated charts both miss η_n K.
- [Period-14 parity Hasse jets](https://github.com/eliottcassidy2000/math/blob/e859af322b7659fc4a8816b3400c09cfd8364534/01-canon/theorems/THM-2043-period14-parity-hasse-jet-completeness.md): complete finite jets are not a source-height statement. Here endpoint translates recover the stipulated local carrier exactly.
- [Three-axis ghost cube with a mixed carry](https://github.com/eliottcassidy2000/math/blob/e859af322b7659fc4a8816b3400c09cfd8364534/05-knowledge/results/absolute_ghost_hidden_dyadic_carry_three_axis_20261210.md): jointly hidden information can be revealed by reversing a comparison. Here the hidden digit is the difference **after division on both charts**.

## Replay

2,115,081 finite coefficient rows were enumerated at small p,a,n, and all 20,919 products of their hidden rows were checked to vanish.

```js
function replay(){
 let scalar=0,products=0;
 for(const [p,a] of [[2,1],[2,2],[2,3],[3,1]])for(let n=1;n<=3;n++){
  const N=p**a,M=p**n;
  if(M**N>20_000_000)continue;
  const mod=x=>(x%M+M)%M, ghost=[];
  for(let ob=0;ob<M**N;ob++){
   let k=ob,x=Array(N).fill(0);
   for(let j=0;j<N;j++){x[j]=k%M;k=Math.floor(k/M)}
   if(mod(x.reduce((s,v)=>s+v,0)))continue;
   let ok=true;
   for(let j=1;j<=a&&ok;j++){let l=p**j,m=l/p,z=Array(l).fill(0);
    for(let u=0;u<N;u++)z[u%l]=mod(z[u%l]+x[u]);
    for(let b=0;b<m&&ok;b++)for(let v=1;v<p;v++)if(z[b+v*m]!==z[b]){ok=false;break;}
   }
   scalar++;
   if(ok)ghost.push(x);
  }
  let h=0;
  for(let j=0;j<a;j++)h+=(j?p**(j-1)*(p-1):1)*Math.min(n,a-j);
  if(ghost.length!==p**h)throw Error("wrong ghost order");
  for(let x of ghost)for(let y of ghost){
    let z=Array(N).fill(0);for(let i=0;i<N;i++)for(let j=0;j<N;j++)z[(i+j)%N]=mod(z[(i+j)%N]+x[i]*y[j]);
    if(z.some(r=>r))throw Error("not square zero");products++;
  }
 }
 return {scalar,products};
}
console.log(replay());
```
