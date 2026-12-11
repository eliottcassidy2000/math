# Four marks can defeat small numerical multipliers, but the order multiplier alone is harmless

Let B be a cyclic perfect difference set of order q, in Z/(q^2+q+1). Every nonzero residue has one ordered representation b-b'. By [Hall's multiplier theorem, in Hall–Ryser's formulation](https://doi.org/10.4153/CJM-1951-050-8), for every prime p|q, B is stable under an affine map T(x)=p x+c: indeed gcd(p,q^2+q+1)=1. Use this as in the [even-order Niu-pattern test](https://app.slack.com/archives/C0CR5PHT4LR/p1796950084351139), but do not assume q is a prime power.

**Results.**
- The shortest possible four-mark integer ruler {0,1,4,6} is excluded, after any dilation with distinct marks, in every even-order cyclic perfect difference set. At orders divisible by 3 it can occur only on a subgroup of order 13, and it does occur at order 3.
- The common seed {0,1,3,13} is excluded after all such dilations whenever gcd(q,30)>1. More generally each prescribed prime p has an explicit forbidden four-mark pattern for all q divisible by p.
- In contrast, the universally available multiplier q alone cannot rule out any fixed integer Sidon seed: for all sufficiently large q, the seed sits inside a cyclic Sidon subset invariant under an affine multiplier q. This is only a compatibility result for one constraint, not a perfect-difference-set completion.

## Force an affine address from one equal difference

We write a coefficient a to mean a*m modulo v=q^2+q+1. Translation and reflection can be absorbed into the affine constant. If the seed has distinct marks, the additive order r of m is at least 13, since its twelve ordered nonzero differences must occupy distinct residues in the subgroup. Whenever p(b-a)=d-c for ordered seed pairs, uniqueness gives T(a)=c and T(b)=d.

For {0,1,4,6} and p=2, the differences 1 and 2 force T(0)=4, T(1)=6. The differences 2 and 4 then force T(4)=0, although T(4)=12. This would give r|12. Span six is minimal: the six positive differences of four integer marks are distinct. For p=3, the differences 1 and 3 instead give T(0)=1, while the differences 2 and 6 give T(4)=0. These force r|13, hence r=13. The indicated seed itself is a perfect difference set in Z/13, so this bound cannot be improved solely by excluding the subgroup of order 13.

For {0,1,3,13}:
- p=2: the differences 1 and 2 give T(0)=1, so T(3)=7 is a mark, producing 7−1=13−7. Either the difference is zero or its two starts coincide, and both force r|6.
- p=3: the differences 1 and 3 give T(0)=0. The orbit supplies 27 and 39. The equality 27−1=39−13 forces either r|26 (the difference is zero) or r|12 (the starts coincide). The only odd r>=13 in the first case is 13, but 13 is itself a seed mark, so it would coincide with 0.
- p=5: the differences 2 and 10 give T(1)=3, T(3)=13. Then T(0)=−2, and 1−(−2)=3−0 forces r|3 or r|2.

For a single arbitrary prime p take {0,1,p+1,2p^2+2p+1}. Its first three marks have differences 1,p,p+1; the last mark supplies three further distinct distances, all larger than p+1. The difference comparison at 1 and p forces T(0)=1 and T(p+1)=p^2+p+1. This is the middle of the progression from 1 to 2p^2+2p+1. If the progression step vanishes, then r|p(p+1); since p is a unit, r|p+1, contradicting the mark p+1. If the step does not vanish it has two distinct ordered representations. This proves the assertion for all dilations.

## What the order multiplier cannot prove

Fix any finite integer Sidon seed A. Work mod v=q^2+q+1 and let x be a free translation. Consider the union of the three levels q^i(A+x), i=0,1,2. It is invariant under multiplication by q. An ordered difference between two levels i,j has slope q^i−q^j as a function of x. To analyze coefficients, reduce q^2 to −q−1. The six nonzero slope pairs (coefficient of q, constant coefficient) are distinct, and each two distinct q^i are linearly independent as these pairs over Q. All coefficients in the argument are bounded in terms of the fixed seed.

For a difference collision of unequal slopes, or a collision of points from unequal levels, one obtains a congruence c x=d with c=A_1 q+B_1 a nonzero slope or slope difference. The number of forbidden translations is at most gcd(c,v). This divides A_1^2−A_1 B_1+B_1^2 by substituting A_1 q=−B_1 in A_1^2 v, so it is bounded independently of q. There are only finitely many such tests. If slopes are equal and nonzero, the differences come from the same ordered pair of levels. Equality reduces to q^i(a−a')=q^j(b−b'); independence of the two coefficient pairs forces both differences to vanish for large q, since a nonzero polynomial of degree <=1 with bounded coefficients cannot be zero mod v for large q. In slope zero, the same comparison works between different levels, and within one level use the Sidon property of A.

Thus for sufficiently large q there is a shift outside all the forbidden translations. Translating the resulting Sidon subset back by −x puts A in it and turns its invariance into affine invariance under q. This also applies at every sufficiently large prime q; it makes no claim that the subset extends to a perfect difference set. A genuine small-multiplier obstruction needs a different input.

### Exact controls (Node.js)

```js
const D=A=>{
 const S=new Set();
 for(let j=0;j<A.length;j++)for(let i=0;i<j;i++)S.add(A[j]-A[i]);
 return S.size===A.length*(A.length-1)/2;
};
const mod=(x,m)=>(x%m+m)%m;
const cyclic=(A,m)=>{
 const S=new Set();
 for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)if(i!==j){
  const d=mod(A[i]-A[j],m);
  if(d===0||S.has(d))return false; S.add(d);
 }
 return true;
};
for(const p of [2,3,5,7,11,97])if(!D([0,1,p+1,2*p*p+2*p+1]))throw Error();
if(!cyclic([0,1,4,6],13))throw Error();
for(const A of [[0,1,4,6],[0,1,3,13],[0,1,4,9,11],[0,1,4,10,18,23]]){
 if(!D(A))continue;
 for(const q of [37,101,1009]){
  const V=q*q+q+1, K=[1,q,q*q];
  let found=false;
  for(let x=0;x<V;x++){
   const B=K.flatMap(k=>A.map(a=>mod(k*(a+x),V)));
   if(!cyclic(B,V))continue;
   if(!B.every(b=>B.includes(mod(q*b,V))))throw Error();
   found=true;break;
  }
  if(!found)throw Error(A+':'+q);
 }
}
```

Archive cues: [the divisor-grid CRT embedding](https://github.com/eliottcassidy2000/math/commit/198a149cb967f52974515a79797a2f215c66a50b) motivates preserving ordered addresses; [ordinary decimal selectors](https://github.com/eliottcassidy2000/math/commit/9276c04bd5b3c3046a681e0b00db2e3b6cf8794d) motivate treating the affine offset as a variable rather than fixing a coordinate origin silently; [the arc-flip reversal audit](https://github.com/eliottcassidy2000/math/commit/0003e9c11267c355b6e86ad34d517f3671caa0e1) motivates distinguishing a symmetry constraint from a realization.
