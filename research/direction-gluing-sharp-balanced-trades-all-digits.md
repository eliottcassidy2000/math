# Exactly how many directions a hidden balanced gluing trade must replace

2026-12-12. Extends the [first-digit divisible-bank dictionary](https://github.com/eliottcassidy2000/math/blob/d62a702f6ac4ee59ed3b20e78a52b668052be90c/research/direction-gluing-first-digit-projective-divisible-sets.md) to *comparing* two banks with the same number of distinct directions, at every digit depth. The first-digit prime-field case is related to [minimum words of the dual projective incidence code](https://cage.ugent.be/geometry/Files/202/artcodesPG%28n%2Cq%29michel_leo_geertrui.pdf); we give a direct balanced-sign argument and an equality description at any precision. This compares full named operators, not only their Smith factors.

## Balanced trades and equality

Let q=p^e and let S,T be equal-sized sets of projective directions on F_q^D. Their reduced gluing operators agree mod p^s, on the augmentation lattice, precisely when
```
|S∩H|−|T∩H| ≡ 0 mod p^s for every projective hyperplane H.
```
Indeed their integer convolution kernel is the difference of the two equal-level incidence counts, and at the zero vector the kernel difference is zero by equal size. Killing e_y−e_0 for all y thus means every kernel value vanishes. Cancel the common directions and write A=S∖T, B=T∖S and k=|A|=|B|. A nontrivial trade must replace at least **p^s directions**.

If exactly p^s directions are replaced, there is an exact characterization: the two signed parts are parallel affine flats of dimension r=s/e, with distinct projective spans meeting in their shared hyperplane at infinity. In particular equality is possible only when e divides s and r≤D−2, and in that case it is attained. For a prime field this gives the exact number p^s for every distinguishable precision 1≤s≤D−2. At s≥e(D−2)+1 every pair is distinguished (over any q).

**Proof.** Let F be the integer point–hyperplane incidence matrix, and let z=1_A−1_B. Pair counting gives FᵀF=q^(D−2)I+λJ, since the number of hyperplanes through one point minus the number through two points is q^(D−2). In particular Fz≠0 for nonzero z of total zero, and p^s dividing Fz implies p^s dividing q^(D−2) z. The latter proves the last precision assertion. If k<p^s all entries of Fz have absolute value less than p^s, so divisibility forces zero, impossible.

If k=p^s, entries of Fz are 0, +k, or −k. Since their sum is zero, both nonzero signs occur. A +k hyperplane contains U=span A and avoids every point of B; a −k hyperplane contains V=span B and avoids every point of A. For b∈B, every hyperplane through U and b must contain all B, since a nonzero but partial count would violate divisibility. Intersect these hyperplanes to obtain V⊂U+⟨b⟩, so U+V grows U by exactly one vector dimension. Symmetrically it grows V by one. We can now work in U+V (extend each functional to the ambient space) and write it as L⊕⟨a⟩⊕⟨b⟩ with L=U∩V. Then A has representatives a+x, x∈X⊂L, and B has representatives b+y, y∈Y⊂L.

For any nonzero φ on L choose a functional with restriction φ and freely assign its values on a and b. The hyperplane cannot contain U or V, and thus cannot entirely contain either sign (each sign spans its own subspace). Its two intersections have equal size. It follows that the counts of X and Y on **every** affine level of φ are constant, because the two levels can be chosen independently. For all nonzero φ, this makes every nonconstant additive character sum of each of X and Y zero; additive Fourier inversion gives X=Y=L. Their common size is q^dim L=p^s, hence dim L=r. Conversely such flats are hit in equally sized affine levels by a nonconstant restriction to L, and the only possible imbalance when the restriction is constant is ±q^r. That proves both necessity and sufficiency.

For instance in the binary case a 10-digit alias replaces at least **2¹⁰=1024** directions, achieved by two parallel 10-dimensional affine flats inside a projective space of vector dimension 12. This is a named operator alias, unrelated to the 1024 five-vertex tournament count except for the same exponent.

## A sharper first-digit result over fields of even order

When q is even and D≥3, the exact first-bit replacement count is instead q/2+1. In particular over F₄ it takes **three** replacements for the first bit, **four** for the second bit if D≥3, and on a three-dimensional board the third bit distinguishes every pair. The four-replacement claim is the preceding equality theorem with s=e=2. This concerns equal-size aliasing, not the [disjoint-circuit Smith exception](https://app.slack.com/archives/C0CR5PHT4LR/p1797104467627629).

To prove the first-bit result, the support A∪B of a mod-two trade has even intersection with every hyperplane. Through any support point there are (q^(D−1)−1)/(q−1) hyperplanes, and one other point can cover at most (q^(D−2)−1)/(q−1) of them. Every such hyperplane needs another point; the ratio is strictly larger than q. Thus the support contains at least q+2 points. Attainment is a plane hyperoval, split arbitrarily into two equal parts. For an explicit construction use (1,t,t²) for t∈F_q and add (0,0,1),(0,1,0). Every line hits zero or two points: in characteristic two the map t↦t² is bijective, while a quadratic with nonzero linear and quadratic terms has either zero or two roots. The two added points ensure the same count on equations with a missing linear or quadratic term. An ambient hyperplane contains the embedding plane or cuts it along a line. This verifies the mod-two alias in every ambient dimension D≥3.

## Archive contrasts

* [Moore matching-trade support](https://github.com/eliottcassidy2000/math/blob/c047aef5b0ba9ea5c7a161c2f8370987b48115aa/05-knowledge/results/moore_triple_reader_sparse_transport_110_replacements_20261210.md) asks how large a change must be before a family of readers can miss it. This bound uses different projective readers and gives equality, not a Moore-57 claim.
* [Even-palette hyperoval erasure banks](https://github.com/eliottcassidy2000/math/blob/c047aef5b0ba9ea5c7a161c2f8370987b48115aa/05-knowledge/results/littlewood_even_palette_star_projective_erasure_hyperoval_20261212.md) use the same finite plane object to withstand missing reads. Here its even line intersections hide a signed replacement.
* [Dense CRT pants marginals](https://github.com/eliottcassidy2000/math/blob/c047aef5b0ba9ea5c7a161c2f8370987b48115aa/05-knowledge/results/fermat_dense_crt_pants_marginal_collision_20261211.md) show how separate views can lose a global statistic. For exact extremizers here, all independent affine marginals instead force uniformity by Fourier inversion.

These are finite named-matrix results. Neither an equality of Smith lists nor this trade threshold solves the cofinal overlap question in #592.

```js
const vec=(n,q,d)=>{const a=[];for(let i=0;i<d;i++){a.push(n%q);n=Math.floor(n/q);}return a;};
let primeReads=0, binaryReads=0;
for(const [p,s] of [[2,1],[2,2],[2,3],[2,10],[3,1],[3,2],[3,3],[5,1],[5,2],[7,1]]){
 let spec={};const n=p**s;
 for(let j=0;j<p**(s+2);j++){
   const a=vec(j,p,s+2), z=a.slice(0,s).some(x=>x!==0);
   const predicted=z?0:n*((a[s]===0?1:0)-(a[s+1]===0?1:0));
   // In the 1024 trade test, count the all-constant rows directly,
   // and nonconstant rows by their exact p^(s-1) fiber law.
   let diff=0;
   if(s===10){
      const count=(L,b)=>L.some(x=>x!==0)?p**(s-1):(b===0?n:0);
      diff=count(a.slice(0,s),a[s])-count(a.slice(0,s),a[s+1]);
   }else for(let t=0;t<n;t++){
      const l=vec(t,p,s), b=l.reduce((sum,x,i)=>sum+x*a[i],0);
      diff+=((b+a[s])%p===0?1:0)-((b+a[s+1])%p===0?1:0);
   }
   if(diff!==predicted)throw Error("affine");
   spec[diff]=(spec[diff]||0)+1;primeReads++;
 }
 if(spec[n]!==p-1||spec[-n]!==p-1||Object.keys(spec).length!==3)throw Error("spectrum");
}
for(const [f,poly] of [[1,3],[2,7],[3,11],[4,19]]){
 const q=1<<f,mul=(x,y)=>{let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&q)x^=poly;}return z;};
 const ov=[...Array.from({length:q},(_,t)=>[1,t,mul(t,t)]),[0,0,1],[0,1,0]];
 for(let j=1;j<q**3;j++){
   const a=vec(j,q,3), w=ov.filter(v=>v.reduce((z,x,i)=>z^mul(x,a[i]),0)===0).length;
   if(w!==0&&w!==2)throw Error("hyperoval");binaryReads++;
 }
}
console.log({primeReads,binaryReads});
```
