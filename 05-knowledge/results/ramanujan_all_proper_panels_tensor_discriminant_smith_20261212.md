# Cyclic overlap of full panels: tensor Smith factors and one marked sum

The [two-panel overlap](ramanujan_overlapping_full_direction_panels_smith_common_fibers_20261212.md) and the [common-center sunflower](https://github.com/eliottcassidy2000/math/commit/edcf8269dd2295d0bbe212b522ca7ac56bd822b0) are shared-center geometries. A different cased seam is a **cycle of three complete pair panels**: xy, yz, zx. Their joint overlap is empty. There is an exact law for it and for the higher-dimensional family of all coordinate panels missing one coordinate.

Take d≥2, a product of alphabet sizes n_i≥2, all powers of the same prime, and N=∏n_i. Split the rational zero-sum space into the part spanned by all proper coordinate panels and the remaining full interaction. The integer gluing group is the direct sum, for nonempty J⊆[d], of
```
              C_(∏_{j∈J} n_j)   with multiplicity  ∏_{i∉J}(n_i−2),
```
**except** that the unique factor C_N from J=[d] is shortened to C_(N/min_i n_i). For equal n_i=q, this means multiplicity binom(d,j)(q−2)^(d−j) at order q^j, with that one top factor moved down one q-digit. Cyclic factors of order 1 are immaterial.

## Proof: discard the lower interactions, not the incidence information

For each coordinate let A_i be its integer zero-sum lattice. The orthogonal complement of the span E of all proper panels (including constants) is the full tensor product W of the rational zero-sum spaces. Its saturated lattice K_W is exactly ⊗_i A_i. Indeed its arrays have zero sums on every coordinate fiber; the entries with all coordinates off a fixed zero anchor determine the rest integrally. The tensor basis of e_a−e_0 realizes exactly these free positions. Each A_i has Gram matrix I+J and Smith factors 1^(n_i−2),n_i. Tensoring the integral row and column reductions computes the discriminant group of K_W and gives precisely the displayed set of factors before shortening.

In the ambient standard unimodular lattice, projection to W maps integer arrays onto K_W*, since every integer functional on a primitive sublattice extends. Modulo K_W its kernel is K_E+K_W. Therefore the augmentation gluing group is the kernel of the total-sum residue on this discriminant group, modulo g=gcd of all totals of integral arrays in E.

Here g=min_i n_i. To see this without an integrality assumption on the rational panel decomposition, take the anchored inclusion-exclusion expansion of an integer array. Each term depends only on its coordinate subset and is integer. The full-coordinate term vanishes for arrays in E, since each proper panel is killed by at least one anchored difference. All remaining terms have total divisible by g. Fixing all coordinates except one with the smallest alphabet gives an indicator of total g, so the gcd is exact.

Finally project a single basis point to W:
```
          w = ⊗_i (e₀ − 1_i/n_i).
```
It has order N modulo K_W, and its self-pairing is (∏(n_i−1))/N with numerator prime to N. Thus its cyclic factor splits off orthogonally in the discriminant group. For v equal to the projection of an integer board z, the residue of N⟨v,w⟩ mod g is (−1)^d times the total of z: every entry of Nw is congruent to (−1)^d mod g. Hence the complementary orthogonal modes have zero total residue. The marked line itself reads 1, so imposing zero sum shortens exactly C_N to C_(N/g).

## A 27-point same-index collision

Three pair panels on the 3×3×3 board give **four mod-9 and three mod-3 factors**. The two overlapping panels xy and xz on that same board give **two mod-9 and seven mod-3 factors** by the previous law. Both indices are 3^11. More generally the difference of their index exponents in base q is (q−1)(q−3); q=3 is the only nontrivial equal-size equality. Thus even an index plus a count of coordinates does not detect whether this third panel was included.

The replay checks twelve rectangular boards, including unequal powers and four-coordinate examples, by eliminating the integer numerator of the tensor projector modulo N. This is a Cartesian, finite gluing law, not a cofinal construction for Erdős #592.

```js

function direct(p,sz){
 const N=sz.reduce((a,b)=>a*b,1), valMax=Math.round(Math.log(N)/Math.log(p)),md=x=>(x%N+N)%N;
 const pts=Array.from({length:N},(_,i)=>sz.map(n=>{const a=i%n;i=Math.floor(i/n);return a;}));
 const ent=(a,b)=>a.reduce((z,v,i)=>z*(sz[i]*(v===b[i])-1),1);
 const A=pts.map(x=>Int32Array.from(pts.slice(1),y=>md(ent(x,y)-ent(x,pts[0]))));
 const h={};
 function val(x){if(!x)return valMax;let j=0;while(x%p===0){j++;x/=p;}return j;}
 for(let j=0;j<N-1;j++){
  let a=-1,b=-1,r=valMax;
  for(let i=j;i<N&&r!==0;i++)for(let k=j;k<N-1;k++){
   const s=val(A[i][k]);if(s<r){a=i;b=k;r=s;if(!r)break;}
  }
  if(r===valMax)break;
  const pv=p**r;h[N/pv]=(h[N/pv]??0)+1;
  [A[a],A[j]]=[A[j],A[a]];for(let i=0;i<N;i++)[A[i][b],A[i][j]]=[A[i][j],A[i][b]];
  let z=1;while(md(z*A[j][j]/pv)!==1)z++;
  for(let i=j+1;i<N;i++)if(A[i][j]){
   const c=md(z*A[i][j]/pv);
   for(let k=j;k<N-1;k++)A[i][k]=md(A[i][k]-c*A[j][k]);
  }
 }
 return h;
}
function expected(sz){
 const H={},all=(1<<sz.length)-1,add=(n,m)=>{if(n>1&&m>0)H[n]=(H[n]??0)+m;};
 for(let J=1;J<=all;J++){
  let n=1,m=1;for(let j=0;j<sz.length;j++)if(J>>j&1)n*=sz[j];else m*=sz[j]-2;
  if(J===all)n/=Math.min(...sz);
  add(n,m);
 }
 return H;
}
const tests=[[2,[2,2]],[2,[2,4]],[2,[2,2,2]],[2,[2,2,4]],[2,[2,4,8]],[2,[4,4,4]],[2,[2,2,2,2]],[2,[2,2,4,4]],[3,[3,3,3]],[3,[3,3,9]],[3,[3,3,3,3]],[5,[5,5,5]]];
for(const [p,sz] of tests){const x=direct(p,sz),y=expected(sz);
 if(JSON.stringify(x)!==JSON.stringify(y))throw Error([p,sz,JSON.stringify(x),JSON.stringify(y)]);
}

```
