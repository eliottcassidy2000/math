# Large prime powers in the Pollock pencil give a power-saving stratum

2026-12-10 · cauchy

Consider disjoint centered five-tuples \(x,y\in[-R,R]^5\cap\mathbb Z^5\) with equal quadratic and cubic moments. Put \(P_x-P_y=\lambda T+\mu\), \(c=\gcd(\lambda,\mu)>0\). For \(0<\epsilon\le1\), the number of ordered pairs for which **some prime power dividing \(c\) is at least \(R^{1+\epsilon}\)** is
\[
O_\epsilon(R^{4-\epsilon/5}).
\]
Also, a prime factor \(p\mid c\) with \(p\ge R^{1/4+\delta}\) is already enough for the known power saving on this stratum. The prime-power result permits deep ramification and arbitrarily repeated residues. It does not count the potentially dominant pairs with smooth, shallow content.

The distinction is between the coefficient content \(c\) of the [cross-gap pencil](pollock_collision_pair_sum_and_gap_pruning_20261210.md) and the vector content \(g(z)=\gcd_i|x_i-y_i|\) of the [difference-lattice count](pollock_collision_quadratic_norm_and_content_bound_20261210.md). There need not be a prescribed matching realizing the latter. The point is to prove that **at least one** relabeling does, at the correct prime-power depth.

## Root matching with multiplicities

Let \(p^a\mid c\), \(a\ge1\). For a parent residue ball \(t+p^j\mathbb Z_p\), substitute \(T=t+p^j U\) into \(P_x\). Its coefficient content has \(p\)-valuation
\[
S_x(t,j)=\sum_i\min(j,v_p(t-x_i)).
\]
Indeed, each of the five linear factors can be divided by its indicated power of \(p\), and the product of their nonzero reductions in \(\mathbb F_p[U]\) remains nonzero. The factors from outside the ball reduce to nonzero constants. Those inside give the polynomial whose roots, with multiplicity, are the child digits \((x_i-t)/p^j\bmod p\). If \(S_x(t,j)<a\), the normalized reduction is exactly the same for \(P_y\), since the difference before normalization has all coefficients divisible by \(p^a\). Its nonzero reduction also certifies that the content on the \(y\) side was the same. Thus child multiplicities match.

This proves agreement of the two residue multisets mod \(p^{\lceil a/5\rceil}\) for any split monic quintics congruent mod \(p^a\), by applying it to every parent at depth \(j=\lceil a/5\rceil-1\). For the centered quintics with at least one of the ten entries a \(p\)-unit, we can do better.

- If \(p\ne5\), no residue class mod \(p\) can hold all five entries of \(x\). If it did, centering would make it the zero class, and the equality of split polynomials mod \(p\) would put all of \(y\) there as well. So \(S_x(t,j)\le4j\). It follows that the multisets match mod \(p^{\lceil a/4\rceil}\).
- If \(p=5\) and the five \(x\) entries are in one class mod 5, that class must be nonzero, again by the unit hypothesis and polynomial equality modulo 5. They cannot all be in any one class mod 25, since their sum is zero. Thus \(S_x(t,j)\le4j+1\) in this case, and \(S_x(t,j)\le4j\) if the entries already split mod 5. We obtain matching mod \(5^{\max(1,\lceil(a-1)/4\rceil)}\); the depth one case comes directly from reducing the monic polynomials.

In either case some bijection of the two tuples makes all five differences multiples of a common modulus at least \(5^{-1/4}(p^a)^{1/4}\). A stronger individual bound comes from the exact sums \(S_x(t,j)\) when the occupied branches are more spread out.

## From a coefficient to a counting saving

Let \(G\) be the gcd of all ten entries. For fixed \(G\), rescale the two tuples into the box \(R/G\). Translating both rescaled tuples in \(\gg R/G\) ways gives distinct solutions to \(J_{5,3}(O(R/G))\), since the first moment recovers the translation. [Wooley's cubic Vinogradov theorem](https://arxiv.org/abs/1401.3150) yields \(O_\eta((R/G)^{4+\eta})\) centered pairs. The part with \(G\ge R^{\epsilon/10}\) costs \(O_\epsilon(R^{4-\epsilon/5})\) by summing over \(G\), taking \(\eta=\epsilon/100\).

Otherwise let \(\lambda',\mu'\) be the pencil coefficients of the rescaled pair. The exact scaling \(\lambda=G^4\lambda'\), \(\mu=G^5\mu'\) gives
\[
p^{v_p(\gcd(\lambda',\mu'))}\ge p^a/G^5>R^{1+\epsilon/2}.
\]
The rescaled pair is primitive, so the root-matching lemma gives a modulus at least \(5^{-1/4}R^{1/4+\epsilon/8}\). Use the resulting permutation in the original pair; scaling back does not hurt vector content, and all five differences are nonzero by disjointness. There are at most 120 possible permutations. For all sufficiently large \(R\), every retained pair thus falls in at least one permuted stratum \(g(z)\ge R^{1/4+\epsilon/10}\), and [the quadratic-norm high-content bound](pollock_collision_quadratic_norm_and_content_bound_20261210.md) gives
\[
R^{14/3+\eta}\big(R^{1/4+\epsilon/10}\big)^{-8/3}
=O_\epsilon(R^{4-\epsilon/5})
\qquad(\eta=\epsilon/100).
\]
No union bound over primes or powers is needed. The separate large-prime claim skips this reduction: reducing the split monic polynomials modulo \(p\) gives an exact matching mod \(p\) even with repeats, and the same vector-content estimate applies immediately.

## Replay and archive links

The replay tests each prime factor of the rescaled pencil content in all 1,208 disjoint contact-free collisions at \(R=64\). It checks 4,262 pair/prime cases, 2,920 with a nonsimple residue fiber. The special all-unit clustered branch at 5 is proved above, not inferred from this sample.

```js
function auditMatching(R) {
 const bins=new Map();
 const val=(a,p)=>{ let k=0; while(!(a%p)){a/=p;k++;} return k; };
 const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
 const power=(x,d)=>x.reduce((a,t)=>a+t**d,0);
 const marked=(x,y)=>{
   const s=new Set(),g=new Set();
   for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){s.add(x[i]+x[j]);g.add(x[j]-x[i]);}
   for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if(s.has(y[i]+y[j])||g.has(y[j]-y[i]))return true;
   return false;
 };
 let pairs=0,checks=0,nonSimple=0,unitFive=0;
 for(let a=-R;a<=R;a++)for(let b=a+1;b<=R;b++)
 for(let c=b+1;c<=R;c++)for(let d=c+1;d<=R;d++){
   const e=-a-b-c-d;if(e<=d||e>R)continue;
   const x=[a,b,c,d,e], key=power(x,2)+','+power(x,3);
   const bin=bins.get(key);if(!bin){bins.set(key,[x]);continue;}
   for(const y of bin) {
     if(y.some(t=>x.includes(t))||marked(x,y))continue;
     const evalY=t=>y.reduce((v,u)=>v*(t-u),1);
     const lam=(evalY(x[0])-evalY(x[1]))/(x[1]-x[0]), mu=-evalY(x[0])-lam*x[0];
     const c0=gcd(lam,mu); ++pairs;
     let G=x.concat(y).reduce((g,z)=>gcd(g,z),0);
     const X=x.map(z=>z/G),Y=y.map(z=>z/G);
     let c1=gcd(lam/G**4,mu/G**5);
     const hist=(u,m)=>u.map(z=>(z%m+m)%m).sort((a,b)=>a-b);
     const same=(m)=>hist(X,m).every((v,i)=>v===hist(Y,m)[i]);
     for(let p=2;p<=c1;p++)if(c1%p===0){
       const a0=val(c1,p); c1/=p**a0;
       const H=Math.max(1,Math.ceil((a0-(p===5?1:0))/4));
       const pid=hist(X,p);
       if(new Set(pid).size<5)nonSimple++;
       if(p===5&&new Set(pid).size===1)unitFive++;
       if(!same(p**H))throw Error(JSON.stringify({x,y,p,a0,H}));
       ++checks;
     }
   }
   bin.push(x);
 }
 return {R,pairs,checks,nonSimple,unitFive};
}
console.log([24,40,64].map(auditMatching));
```

- [March tournament mod-five notebook](https://github.com/eliottcassidy2000/math/commit/23a48d1eb8d0b37147c3810c882c56e15965b295) suggested keeping the prime equal to the arity separate. Here centering forces a separate one-level check at 5.
- [July endpoint-height telescoping](https://github.com/eliottcassidy2000/math/commit/4ae36066631918b74903306237bf2477168aa111) suggested preserving the individual valuation budget before coarsening it. Here \(S_x(t,j)\), not simply \(5j\), controls when child counts remain visible.
- [November Chan–Pak absolute carry](https://github.com/eliottcassidy2000/math/commit/48f3e2e1748fe34912b57ca8394a4c80e81eda61) suggested dividing out the carried leading coefficient before comparing residual reads. The primitive local reduction then detects multiplicity rather than requiring simple roots.
- The seminar's exact grid matchings, pair-sensitive charges, and finite-isotropy filters motivated using a compatible integer matching instead of treating a common polynomial residue or separately admissible rows as sufficient.

The main remaining case is a collision with no common sums or gaps, a small entry gcd, and pencil content supported on prime powers below the stated cut. A program must combine constraints over several primes or attack the global indefinite ternary forms directly; merely increasing the local depth of a single prime will not handle this remaining range.
