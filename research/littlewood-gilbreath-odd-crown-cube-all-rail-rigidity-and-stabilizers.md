# All-dimensional rigidity and symmetry of odd crown cubes

The [odd-product construction](https://github.com/eliottcassidy2000/math/blob/4b42bb205b13f000f8f55f5a1dbbe82018548423/research/shannon-gilbreath-exact-crown14-width15-odd-product-construction.md) and the [two-rail converse](https://github.com/eliottcassidy2000/math/blob/8bb383a106094b2f54aef14b6d05581fcf5ff16e/research/shannon-crown-parallelogram-independent-odd-rails-rigidity.md) extend to every number of rails. Independence is necessary for the specified hypercube seed, not for arbitrary rectangle seeds.

## Every rail is forced

Let G be finite abelian of odd order and a_1,...,a_d nonzero. Write A=prod_i (1+x_i) in the group ring, where x_i denotes a_i. Suppose A has binary coefficients and a binary disjoint B gives
```
A^- B = 2^(d-1)(J-1).
```
Then **G is the internal direct product of the named cyclic subgroups**. Conversely that direct product gives the known unique solution.

To see necessity put S=J-2B, so S is a sign vector and prod_i(1+x_i^-1)S=2^d delta_0. The odd alternating geometric series on a cyclic subgroup is twice the inverse of its corresponding factor. Peel the last factor, writing b=a_d, K=<b>, H=<a_1,...,a_(d-1)> and U=(1+x_d^-1)S/2. Three facts hold:

1. U takes values in {-1,0,1}. By the inverse formula for the remaining factors, U is the convolution of their odd alternating series and vanishes outside H. For each h in H its coefficient is a signed sum over an entire fiber of the surjective product-of-cyclic-groups map to H. Every fiber has odd cardinality. Hence U is ±1 everywhere on H and has total sum 1.
2. A K-cycle missing H would require S to alternate all the way around an odd cycle. Hence every K-coset meets H and H+K=G.
3. Inside each K-cycle, the H-points are spaced by [K:K∩H], an odd number of steps. At each support point the adjacent signs of S are both U there. In between, the signs flip an even number of times. Thus U is constant on the H-points of each K-cycle, so translation by K∩H preserves U on H. Its total sum 1 is then divisible by |K∩H|. The intersection is trivial.

Now restrict U to H. It is the same sign solution for d-1 factors, so induction peels all rails. At d=1 the support is the single generated cyclic subgroup; the sign condition forces it to be all of G. The argument even works for the sign equation without separately assuming that A has binary coefficients: independence supplies that property at the end.

## Count rail tuples, translation classes, and affine symmetries separately

For every prime p dividing |G|, let the cyclic p-primary exponents have multiplicities m_(p,e) for e>0 and total r_p. Put them in d labeled rail slots, with r_p nonzero entries in the p-row. All-zero columns are forbidden. The number K_d of these tables is
```
K_d = sum_(j=0)^d (-1)^j binom(d,j)
          product_p ((d-j)! / ((d-j-r_p)! product_e m_(p,e)!)),
```
where a factor is zero if d-j<r_p. Each full table specifies an ordered list of cyclic rail orders. Each ordered tuple of generators with that list is the image of a unique ordered standard tuple under an isomorphism from the product group to G. Therefore there are |Aut(G)| K_d ordered rail tuples, or |Aut(G)| K_d/d! unordered tuples. In a cyclic group K_d=d! S(omega(|G|),d), where S is the Stirling number that partitions the prime powers into nonempty rails.

The seed itself recovers the **signed** rails. Its ordered difference multiplicity at h is 2^(d-k) precisely when h has k nonzero coordinates, each equal to ±a_i; outside this signed cube the multiplicity is zero. The frequency 2^(d-1) therefore names exactly the d pairs {±a_i}. Reversing a sign simply translates the seed, so there are
```
translation classes = |Aut(G)| K_d / (2^d d!).
```
No such seed has a nontrivial translation stabilizer: its size 2^d is coprime to |G|. A particular seed's affine stabilizer is the group of signed permutations of rails of equal order, with each sign change corrected by its unique translation. Thus **affine orbits are classified by the multiset of cyclic rail orders**, and the stabilizer order is 2^d times the product of factorials of equal-order multiplicities. This is a labeled/unlabeled symmetry distinction; the seed class, its presentations, and its ports are different counts.

Examples: C15 at two rails has eight unordered generator pairs but only two translation classes. C3^3 at three rails has 1,872 unordered tuples, 234 translation classes, 6,318 actual translated sets, and affine stabilizer size 48. C27 and C3 x C9 have no three-rail solution with the same 27 labels.

## Exact checks

The replay forms the signed inverse convolution and checks the direct-product predicate for every tested unordered tuple. Using positive instead of negative shifts here just inverts all group labels, preserving the sign and dependence tests.

| Group factors | Rails | Tuples checked | Unordered solutions |
| --- | ---: | ---: | ---: |
| 9 | 2 | 28 | 0 |
| 3 x 3 | 2 | 28 | 24 |
| 15 | 2 | 91 | 8 |
| 27 | 3 | 2600 | 0 |
| 3 x 9 | 3 | 2600 | 0 |
| 3 x 3 x 3 | 3 | 2600 | 1872 |
| 3 x 5 | 3 | 364 | 0 |
| 3 x 3 x 5 | 3 | 13244 | 96 |
| 3 x 3 x 3 | 2 | 325 | 0 |

```js
console.log((()=>{
function test(ms,d){
 const N=ms.reduce((a,b)=>a*b,1),A=Array.from({length:N},(_,i)=>i);
 const coords=i=>ms.map(m=>{const x=i%m;i=Math.floor(i/m);return x});
 const C=A.map(coords),id=xs=>xs.reduceRight((a,v,i)=>a*ms[i]+v,0);
 const plus=A.map(i=>Uint16Array.from(A,j=>id(C[i].map((x,k)=>(x+C[j][k])%ms[k]))));
 const R=A.map(i=>{const y=[];let x=0;do{y.push(x);x=plus[x][i];}while(x);return y;});
 let ok=0,total=0,w=[];
 function run(i){
  if(w.length===d){
   total++;
   let a=new Int32Array(N);a[0]=1;let sizes=1;
   for(const x of w){const b=new Int32Array(N);let z=1;for(const j of R[x]){for(let k=0;k<N;k++)b[plus[j][k]]+=z*a[k];z=-z;}a=b;sizes*=R[x].length;}
   const sign=a.every(v=>Math.abs(v)===1);
   let reach=new Set([0]);for(const x of w){const v=new Set;for(const i of reach)for(const j of R[x])v.add(plus[i][j]);reach=v;}
   const independent=reach.size===N&&sizes===N;
   if(sign!==independent)throw Error([ms,w,sign,independent]);
   if(sign)ok++;return;
  }
  for(let j=i;j<N;j++){w.push(j);run(j+1);w.pop();}
 }
 run(1);return {ms,d,N,total,ok};
}
return [[[9],2],[[3,3],2],[[15],2],[[27],3],[[3,9],3],[[3,3,3],3],[[3,5],3],[[3,3,5],3],[[3,3,3],2]].map(([m,d])=>test(m,d));
})());
```

This classifies a formal difference tensor and its affine symmetry. It neither classifies arbitrary cyclic rectangle seeds nor provides a statement about the true prime sequence.
