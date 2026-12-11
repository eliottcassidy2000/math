# The three marked boundaries in Roth's progression proof, and what Tate reduction forgets

There are two different Roth theorems in this research program. The graph argument here proves the classical **three-term arithmetic progression** theorem. It does not prove the Diophantine approximation version, effective or otherwise. The Tate model shows precisely which extra data an elliptic local-to-global read would need even for an additive triple.

## A marked pair of pants gives the graph-removal proof

Write a pair of pants as an oriented surface with three boundary circles; its boundary relation is g_1 g_2 g_3=1. For an abelian group G this is a sum-zero holonomy. Mark the three boundary types so that the accepted sectors are A, A, and −2A for A⊂G, where G has odd order. The matching triangle skeleton consists of three copies of G. Join x→y in the first two copies if y−x is in A, y→z in the second and third if z−y is in A, and z→x if x−z is in −2A. A triangle is precisely a closed marked holonomy a+b−2c=0. It is nondegenerate as an additive progression exactly when a,b,c are not all equal.

If A has no nontrivial progression, these are the |G|·|A| triangles given by a=b=c. They are edge-disjoint: any single directed edge fixes the translation and the common difference. Thus the graph has only O(|G|²) triangles, but destroying all its triangles at positive density requires Ω(|G|²) deletions. The [Ruzsa–Szemerédi triangle removal lemma](https://arxiv.org/abs/1211.3487) contradicts this for sufficiently large |G|. A dense subset of [N] embeds into a cyclic group of odd size between 2N and 3N (for all large N); a+b−2c lies strictly between −2N and 2N, so no false congruence appears. This recovers Roth's theorem with the three seam predicates still visible. Ordinary unmarked tournament triangles are not a replacement for those three separate predicates.

## A bad-reduction chart tests how much of a progression survives

Let E_q/K be a split Tate curve at residue cardinality Q, and take coefficient prime p odd, different from the residue characteristic. The [Tate torsion sequence](https://math.berkeley.edu/~fengt/hodge_tate.pdf#page=98) has horizontal subgroup μ_(p^r) and a cyclic quotient; in a chosen torsion basis the points are (a,b) in (Z/p^r)^2. The two vectors v,w representing the oriented steps of a progression are equal exactly when the progression closes.

At prime level and p∤v_K(q), inertia acts by all shears (a,b)→(a+tb,b). Frobenius scales the horizontal line by Q. On a Fermat prime p, there is a Galois-invariant translation tournament (choose a sign ε on each nonzero vector, with ε(−u)=−ε(u)) exactly when Q≡1 mod p. If Q≠1 its multiplicative order is an even divisor of p−1, so some horizontal orbit contains u and −u. If Q=1 the image is just the shear group and no nonzero orbit contains its negative. There are 2^(p−1) choices (2(p−1) nonzero shear orbits paired by negation).

For v=(a,b), w=(c,d) with (b,d)≠(0,0), the joint shear class is completely determined by (b,d,ad−bc). The determinant is the Weil-pairing exponent up to a choice of sign of basis. For fixed equal projected nonzero step, it tests equality of v,w although the two horizontal coordinates separately have been forgotten. Dropping the determinant can lose all genuine progressions: the section b↦(b²,b) has the same projected triples as b↦(0,b), but the former has no nonzero-step triples (the horizontal second difference is 2s²) whereas the latter lifts every projected triple.

## A repeated prime can erase even the entire raw determinant

Assume Q≡1 mod p^r and take q=varpi^(p^e u) for a uniformizer varpi, p∤u and 0≤e<r. Then the Galois image is U_e={(a,b)↦(a+p^etb,b)}. Indeed over the unramified base the necessary roots of unity are fixed, and the Kummer radical for the uniformizer gives precisely the tame inertia image of order p^(r−e) by valuation. For two quotient coordinates b,d, put j_b=min(v_p(b),r) and similarly j_d. Within a fixed pair of marginal orbits there are

    p^max(0,r−e−max(j_b,j_d))

joint shear orbits. Each marginal is an affine coset of p^e b (respectively p^e d); divide the product of the marginal sizes by the joint orbit size, which is their maximum.

In particular take equal projected step b with j=v_p(b)<r−e and equal marginal horizontal residue mod p^(e+j). The invariant horizontal difference a−c ranges over p^(r−e−j) possibilities. Multiplying it by b to form the Weil determinant reduces this to p^max(0,r−e−2j) values. The correction is canonical: v−w lies in the actual horizontal torsion subgroup, without any choice of division; the Weil pairing reads only its [b]-multiple. An example is level 25 for the Tate curve q=11 over the unramified degree-five extension of Q_11. Here b=d=5 and a,c≡0 mod 5, leaving five distinct joint classes. All have determinant zero mod 25 but only one has v=w.

This is a concrete local test for a proposed arithmetic gluing framework: retain boundary data before the nonunit multiplication that erases a torsion class. It does not turn the progression proof into Diophantine Roth. Nor does the local Tate calculation supply a global section estimate or an absolute shtuka.

## Finite orbit replay

```js
const assert=b=>{if(!b)throw Error("failure");};
for(const [p,r,e,want] of [[3,1,0,5],[5,1,0,9],[3,2,0,21],[5,2,0,65],[3,2,1,45],[5,2,1,225]]){
 const n=p**r,T=p**(r-e),pe=p**e;
 const j=x=>{if(!x)return r;let u=0;while(x%p===0){x/=p;u++;}return u;};
 const h=b=>p**Math.min(r,e+j(b));
 assert(Array.from({length:n},(_,b)=>h(b)).reduce((s,v)=>s+v,0)===want);
 for(let b=0;b<n;b++)for(let d=0;d<n;d++){
  const a0=h(b),c0=h(d),orbits=new Set();
  for(let a=0;a<n;a+=a0)for(let c=0;c<n;c+=c0){
   let key=Infinity;
   for(let t=0;t<T;t++)key=Math.min(key,((a+pe*t*b)%n)*n+(c+pe*t*d)%n);
   orbits.add(key);
  }
  assert(orbits.size===p**Math.max(0,r-e-Math.max(j(b),j(d))));
 }
}
```
