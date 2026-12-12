# Two power-rank spectra determine the marked wild binomial algebra

**Proved, December 12, 2026.** In the pure-wild binomial carrier at a p-power cutoff, the internal Frobenius power ranks at the top and after setting the coefficient marker t to zero completely determine the algebra **with t marked**. Consequently they determine the entire t-adic quotient tower with its reduction maps, including the intermediate cutoffs that are not p-powers. For a fixed list of spatial periods the second spectrum is automatic. This complements [Euler's ring-power diagnostic](https://github.com/eliottcassidy2000/math/commit/6460737c3861d4f8c2e3644dc6fed8c8e1a5174c) and [Euclid's tame/wild binomial reduction](https://github.com/eliottcassidy2000/math/commit/6b9ca8186044a39c36fee2a50be9a682cf598624); it is not a claim about trace transport, marked spatial coordinates, or an absolute shtuka.

## Group algebra behind the glued ring

Let K be a perfect field of characteristic p and take

    B=K[t,X_1,...,X_r]/(t^(p^h), X_i^(p^f_i)−t^(p^v_i)),

allowing a zero right side, meaning v_i=∞. Put u=1+t and x_i=1+X_i. The freshman's dream turns the relations into

    u^(p^h)=1,  x_i^(p^f_i)=u^(p^v_i).

A zero right side in the binomial presentation gives x_i^(p^f_i)=1. These are units and the presentation is exactly the group algebra K[G] of the finite abelian p-group on these relations. For example the commutative Laurent presentation becomes the original polynomial presentation because the unit relations make every inverse polynomial. Marking t is marking u−1. At the bottom, B/(t)=K[G/<u>] and is just the tensor product of the truncated spatial factors with lengths p^f_i.

## Recovery from the two spectra

For a finite abelian p-group G, the image of internal p^j-power on K[G] is the linear span of the group-basis elements in p^jG (hereafter use additive notation for G). Thus its rank R_j is |p^jG|, and the successive differences of log_p R_j recover the invariant factors of G. Write S_j for the same ranks on G/H with H=<u>. The coefficient group torus identity is

    |H∩p^jG|=R_j/S_j.

If |H|=p^L then the least k with p^k u in p^jG is exactly κ_j=L−log_p(R_j/S_j). In particular L is already read at j=0. The full height sequence of u, i.e. the largest j with p^k u in p^jG for each k<L, is recovered as max{j:κ_j≤k}.

For completeness, that height sequence is a complete invariant of a single marked group element. In a direct sum of cyclic p-groups, normalize the nonzero coordinates to p^v in a factor of length e and label each by (v,l=e−v). A coordinate (w,m) can be erased by a shear from a different coordinate (v,l) whenever v≤w and l≥m: multiply the generator of the donor coordinate by p^(w−v) in the recipient, which respects its order since l≥m, and subtract that homomorphism from the recipient coordinate. Erase dominated coordinates and duplicate pairs. The survivors, sorted by v, have both v and l strictly increasing. The height of p^k u minus k is the least v among those surviving pairs with l>k. Its jumps give every surviving pair and the final endpoint is L. Since e=v+l, the pairs specify a canonical element of the recovered group, up to permuting equal-length factors.

This recovers (G,u), hence (B,t), from the two spectra. The converse follows since power ranks are ring invariants and a marked isomorphism induces an isomorphism of B/(t). A single marked isomorphism identifies every B/(t^λ), 1≤λ≤p^h, compatibly with reductions. In particular, if the spatial periods are part of the fixed model, the *top spectrum alone* is sufficient, because the bottom is independent of the twists. This applies to a carrier with an actual p-power top; it does not assert reconstruction from a shorter list of observed ranks cut off at a non-p-power top.

## Distinctions and replay

A top spectrum need not classify the marked algebra when periods vary: on C_(p²)×C_p, a nonzero p multiple in the first factor and a generator of the second have the same order p but different heights; the bottom quotients are C_p×C_p and C_(p²). Conversely fixing the coefficient mark does not fix ordered spatial marks: take equal periods p on two axes, with right sides t and t^p, and exchange the twists. The coefficient-marked algebras are isomorphic by exchanging axes, but the same first marked spatial variable cannot satisfy both power relations when t−t^p is nonzero. The quotient maps classified above are not the inclusion and trace maps on coefficient fields.

The exact replay checks 179,486 valuation-vector marks and 656,710 nonzero heights. To compute the quotient invariant factors independently, it takes minimum valuations of all possibly nonzero minors of a diagonal relation matrix with one additional marked relation row. The diagonal minors and minors involving the mark give different readings, combined by the intersection formula.

```js
function audit(){let marks=0, pairs=0, maxOrder=0;
for(let rank=1;rank<=5;rank++){
 function exps(E){
 if(E.length<rank){for(let e=E.at(-1)||1;e<=5;e++)exps(E.concat(e));return;}
 const W=E.reduce((a,b)=>a+b,0),J=E.at(-1),P=Array.from({length:1<<rank},(_,x)=>{let c=0,s=0;for(let i=0;i<rank;i++)if(x>>i&1){c++;s+=E[i];}return [c,s,x];});
 function vals(V){
  if(V.length<rank){for(let v=0;v<=E[V.length];v++)vals(V.concat(v));return;}
  const L=Math.max(...E.map((e,i)=>e-V[i])), I=[0];
  for(let b=1;b<=rank;b++){
   let d=Infinity;for(const [c,s,x] of P){if(c===b)d=Math.min(d,s);if(c===b-1)for(let i=0;i<rank;i++)if(!(x>>i&1)&&V[i]<E[i])d=Math.min(d,s+V[i]);}
   I.push(d);
  }
  const Q=I.slice(1).map((s,i)=>s-I[i]), ks=Array.from({length:J+1},(_,j)=>L-E.reduce((s,e)=>s+Math.max(e-j,0),0)+Q.reduce((s,e)=>s+Math.max(e-j,0),0));
  const recovered=[];
  for(let k=0;k<L;k++){
   const actual=Math.min(...V.map((v,i)=>v+k<E[i]?v+k:Infinity));
   const from=ks.map((z,j)=>z<=k?j:-1).reduce((a,b)=>Math.max(a,b),0);
   if(actual!==from)throw Error([E,V,Q,k,from,actual]);
   const v=from-k;
   if(!recovered.length||recovered.at(-1)[0]!==v)recovered.push([v,k+1]);else recovered.at(-1)[1]=k+1;
   pairs++;
  }
  const list=[...new Set(E.map((e,i)=>[V[i],e-V[i]].join(":")))].map(s=>s.split(":").map(Number)).filter(x=>x[1]>0);
  const anti=list.filter(x=>!list.some(y=>x!==y&&y[0]<=x[0]&&y[1]>=x[1])).sort((a,b)=>a[0]-b[0]);
  if(String(anti)!==String(recovered))throw Error(["antichain",E,V,anti,recovered]);
  marks++;maxOrder=Math.max(maxOrder,W);
 }
 vals([]);
 }
 exps([]);
}
return {marks,pairs,maxOrder};}
console.log(audit());
```
