# One cyclic prime-power Habiro comparison: the exact next-layer lift test (2026-12-10)

**Proved in the ordinary arithmetic restriction model at odd primes.** Fix an odd prime \(p\), a rational cyclic character with image \(C_{p^r}\), and a number field \(K\). If the restricted character \(\alpha\) is trivial, its finite comparison makes the unit split. Otherwise replace \(r\) by the exact exponent of its image over \(K\). Adjoining the cyclic comparison to the actual odd-primary Habiro algebra restricted to \(K\) gives exponent **two exactly when \(\alpha\) lifts to a cyclic character of order \(p^{r+1}\)**; otherwise it gives exponent three. This is the obstruction to one more cyclic layer, not to a lift of the mod-\(p\) shadow. It concerns a finite Artin comparison, not a construction of an absolute shtuka.

## Algebraic square: a two-step cyclic resolution

Put \(k=\mathbb F_p\), \(q=p^r\), \(G=C_q=\langle g\rangle\), \(R=k[G]=k[t]/(t^q)\), \(t=g-1\), and \(I=tR\). Dualizing the unit extension of the regular permutation module gives the augmentation sequence
\[
 0\longrightarrow I\longrightarrow R\longrightarrow k\longrightarrow0.
\]
The dual of its tensor square is represented by the splice
\[
 0\longrightarrow I\otimes I\longrightarrow R\otimes I\longrightarrow R\longrightarrow k\longrightarrow0,
\]
where the middle image is \(I\). Indeed tensor the augmentation sequence with \(I\) and compose its quotient with \(I\hookrightarrow R\); the resulting two-extension is the same composition as the tensor square of the augmentation extension.

The diagonal module \(R\otimes_k I\) is free of rank \(q-1\): on the group basis remove the diagonal action by \(g^j\otimes x\mapsto g^j\otimes g^{-j}x\). In its surjection to \(I\), some basis vector maps to a unit multiple of \(t\), otherwise the image would lie in \(tI\). After rescaling that vector and subtracting its multiples from the rest, the surjection is multiplication by \(t\) on the first summand and zero on the rest. Thus its kernel is
\[
 I\otimes I \simeq k\,t^{q-1}\ \oplus\ R^{q-2}.
\]
With this splitting, the two-extension is zero in the projective components and is \(0\to k\to R\xrightarrow{t}R\to k\to0\) in the trivial one. This is the nonzero periodicity class in \(H^2(G,k)\), by the [cyclic group resolution](https://math.mit.edu/~hrm/palestine/weibel/06-group_homology_and_cohomology.pdf#page=8). It is, up to a nonzero scalar, the class of \(0\to C_p\to C_{p^{r+1}}\to C_{p^r}\to0\), since that central extension is nonsplit and \(H^2(G,k)\) is one-dimensional.

The splitting and the class inflate together along an arbitrary continuous \(\alpha:G_K\to G\). The projective components remain *zero classes* after inflation (no claim that those modules remain projective); the trivial component inflates to the precise obstruction to lifting \(\alpha\) by one cyclic layer. Hence the actual finite unit-fiber square vanishes exactly when that lift exists. The first fiber map does not vanish for a nontrivial regular orbit, and the third vanishes over a number field at odd \(p\) by \(p\)-cohomological dimension at most two.

## Why the analytic factor does not change this answer for rational comparisons

Use the connective analytic unit of [the odd-primary Habiro result](https://github.com/eliottcassidy2000/math/commit/276ddfcf6392efed4344f68be176ecc0b5f3b93b): in particular, its positive degree-one self-extensions vanish. Over \(\mathbb Q\), a finite permutation module factoring through this cyclic \(p\)-group has a finite filtration by trivial \(k\), starting with its unit submodule. Exact realization splits every step additively, giving a retraction onto the realized unit. Adjunction gives an additive map from the finite comparison module to \(A_{\mathbb Q}\) under the unit. Restricting to \(K\) yields the same map into \(A_K\). This is the odd-primary version of [Shannon's finite additive comparison](https://github.com/eliottcassidy2000/math/commit/903530ce83b9a22f86a9d726315c07d123ecbe55), not a multiplicative identification. A map under the unit to \(A_K\) gives a map under the unit from the finite comparison into its product with \(A_K\); projection gives the reverse comparison. The unit-fiber exponents are therefore identical. If restriction lowers the cyclic degree, there are repeated copies of its new regular orbit; the diagonal and a projection give the same exponent as one copy. If the degree becomes one the unit splits.

## Two families with different answers

Over \(\mathbb Q\) the degree-\(p^r\) layer of the \(p\)-cyclotomic tower lifts a further layer and has exponent two. Conversely pick an odd prime \(\ell\ne p\) with \(v_p(\ell-1)=r\) and the degree-\(p^r\) character of conductor \(\ell\). Its inertia is surjective. In a purported cyclic \(p^{r+1}\) lift, any inertia element mapping to a generator would have order \(p^{r+1}\). The tame local relation in an abelian target forces its order to divide \(\ell-1\), a contradiction. Thus its exponent is three. In particular \(p=3,r=2,\ell=19\) is a small example: the degree-three shadow does lift to degree nine, but the degree-nine comparison does not lift to degree 27.

The replay below checks the predicted ranks of the powers of the nilpotent generator on \(I\otimes I\), including at \(q=9\). The exact symbolic decomposition above, not the replay, proves the identification of the extension class.

```js
for(const [p,r] of [[2,2],[3,1],[5,1],[3,2]]){
 const q=p**r,n=q-1,size=n*n;
 const mod=x=>(x%p+p)%p;
 function step(c){const d=Array(size).fill(0);for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  const z=c[n*i+j];if(i+1<n)d[n*(i+1)+j]+=z;
  if(j+1<n)d[n*i+j+1]+=z;
  if(i+1<n&&j+1<n)d[n*(i+1)+j+1]+=z;
 }return d.map(mod);}
 function rank(cols){const piv=new Map();
  for(let c of cols){c=[...c];for(let i=0;i<size;i++)if(c[i]){
   if(!piv.has(i)){const q=Array.from({length:p-1},(_,j)=>j+1).find(x=>mod(x*c[i])===1);
    piv.set(i,c.map(x=>mod(x*q)));break;}
   const b=piv.get(i),a=c[i];for(let j=i;j<size;j++)c[j]=mod(c[j]-a*b[j]);
  }}return piv.size;
 }
 let basis=Array.from({length:size},(_,i)=>Array.from({length:size},(_,j)=>i===j?1:0)), ranks=[];
 for(let k=1;k<=q;k++){basis=basis.map(step);const z=rank(basis);if(z!==(q-2)*(q-k))throw Error("Jordan ranks");ranks.push(z);}
 console.log({p,r,ranks});
}
```
