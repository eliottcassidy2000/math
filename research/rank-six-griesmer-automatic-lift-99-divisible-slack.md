# Divisible slack lowers the automatic rank-six lift cutoff to 99

At rank six, every literal Boolean bank with binary margin m≥99 and length equal to the binary Griesmer bound retains margin m over every prime. No signing or perturbation is needed. This improves the sufficient cutoff 226 from [Fermat's sharp single-coefficient bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/fe85ad04774ca854be1312cfdd2c4c118124718f/sources/fermat-robust-lattice-sharp-negative-walsh-slack-automatic-lift.md). It is **not** a claim that 99 is the true onset, and is distinct from [existence of a chosen optimal integral bank](https://github.com/eliottcassidy2000/math/commit/17391d9c56070f528f56742396d90cc9570d4be7).

Let S=63, M=32, and s=Hx−m1 be the nonnegative binary slack of the bank, indexed by nonzero binary forms u. Put B=Σs. At exact length, B=32 popcount(v)−v for v≡−m mod32 in [0,31]. For an odd homogeneous zero trace Z on the full cube put Δ=32−|Z| and W(u)=Σ_(x∈Z)(−1)^(u·x). For any odd form that is not already binary-visible, Fermat's formula is
```
C−m = (Δ m + Σ s_u W(u))/32,
```
where C is the integer number of retained columns. We use both the integrality of C and a second kind of integrality in s.

## The parity layer of a divisible slack

Put T_x=Σ_(u·x=1)s_u. The same Boolean inverse gives 32x_v=m−B+2T_v. Because B≡m mod32, every T_v is divisible by 16.

Extend the odd-indicator of s to u=0 with bit B mod2. It is orthogonal to every monomial in six Boolean coordinates of degree≤4. For a nonconstant monomial with j distinct coordinates, expand the alternating inclusion-exclusion combination of XORs: 2^(j−1) times the product is an integer combination of parity reads, each having weight divisible by 16. Thus the product has even weight for j≤4. Degree zero vanishes by the chosen bit at zero. The dual of these degree-at-most-four evaluations consists exactly of affine functions: each affine function is orthogonal by monomial degree, they have dimension seven, and the 57 distinct degree-at-most-four Boolean monomials are linearly independent by subset inversion.

Consequently the actual odd entries of s are: if B is odd, all 63 or the 31 nonzero vectors in a linear hyperplane; if B is even, none or the 32 vectors in its complementary affine hyperplane. Remove one unit at each of these positions. The removed vector itself has all T_v divisible by 16, so the remaining vector is twice an **8-divisible nonnegative slack**. This removes a big, not arbitrary, packet of mass. Its contribution ΣW on the removed positions is respectively 64−|Z|, 32(1+1_Z(x))−|Z|, zero, or 32(1−1_Z(x)), by Fourier orthogonality on the cut (x is its marked normal). These are at least Δ when B is odd, and nonnegative when B is even.

## A spill lemma for divisible multiplicities

Let a nonnegative integer bank of total mass A on nonzero binary vectors have all binary hyperplane weights divisible by D, a power of two. If A is not divisible by D, the weight outside any chosen nonzero label u is at least D. Indeed, if that outside weight T is less than D, every form perpendicular to u has zero weight, forcing all the mass onto u, which gives a contradiction.

If D≥4 and A≡1 mod D, then the outside weight is at least **2D**. To prove it, assume T<2D and project all outside labels modulo the line spanned by u. On the projected support span of dimension l, each nonzero binary form has weight exactly D (positive and less than 2D). Boolean inversion gives a common integer multiplicity b=D/2^(l−1) at every nonzero projected label, hence T=2D−b. For each form v with v·u=1, the mass C_v on labels outside u annihilated by v is 1 modulo D, so it is 1 or D+1. As v varies, there are 2^l distinct indexed slots after quotienting the repetitions. Their mean is T/2. Exactly 1+2/b of these slots have value 1; therefore b is 1 or 2. For each nonzero projected label j, the difference between the two lifted multiplicities is, up to a sign convention, −b times the sum of the character of j on those low slots (Fourier inversion on the slots). Its absolute value is at most b, the total lifted multiplicity. But if b=2 there are two low slots and l≥2, and if b=1 there are three low slots and l≥3. A nonzero character constant on the low slots exists in either case (annihilate their at most one or two differences); its absolute sum is two or three. Contradiction.

## Sharpen the lone worst Walsh spike in rank six

Every non-binary-visible odd trace satisfies −W≤(4/3)Δ, **except** the sum of five or six equal nonzero coefficients over characteristic three (augment by a free coordinate in the five-active case). In either exception |Z|=22, Δ=10, there is a unique W=−18, and every other coefficient is at least −2.

Here is a proof inclusive of every odd field. With up to four active coordinates the existing [small-face calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/fe85ad04774ca854be1312cfdd2c4c118124718f/sources/fermat-robust-lattice-sharp-negative-walsh-slack-automatic-lift.md) gives ratio at most one. Free coordinates multiply both counts or cancel the Walsh coefficient. For five active coordinates a target has at most 11 points. At most 10, the homogeneous zero point contributes positively, so −W≤C−2≤8 with 16−C≥6 in the five-coordinate cube. If a target has 11, remove **any** active coordinate: the two distinct four-coordinate targets must have a six-point fiber, so the other four coefficients are equal up to sign by the four-face equality case. Overlapping these assertions makes all five equal up to sign. Characteristic three is necessary, since for other odd characteristics the five equal-coefficient weights have target multiplicity at most ten. Likewise for six active coordinates any target size ≥21 requires an 11-point subtarget on every five-coordinate deletion. Thus all six coefficients must be equal up to sign in characteristic three. The signs and free-coordinate choices in these exceptional families give the small exact table in the replay. The only ratio exceeding 4/3 is the all-equal sign case in each dimension.

For six active coordinates and target size C≤19, −W≤C−2≤(4/3)(32−C). At C=20, the only value that could exceed 4/3 is −W=18, so zero would be the only positive sign and the other 19 zero vectors all negative. Their supports form an antichain: subtracting a proper contained negative zero from another would give a nonzero positive zero. By the LYM inequality, at least 16 of these 19 supports are triples (each nontriple costs at least 1/15 instead of 1/20). Then for every pair i,j, some two-element subset of the other four completes both i and j to zero triples, since at most four triples are missing. All coefficients are equal. A zero triple forces characteristic three, but then the full six-point support is also a positive zero, contrary to the single positive sign. Thus −W≤16 at C=20, as required.

## Evaluation

For ordinary traces put G=(4/3)B for even B, and G=(4/3)(B−31)−1 for odd B; the parity contribution proves C−m≥Δ(m−G)/32. Since 0<Δ≤32 and C is an integer, G<m+1 suffices.

For the exceptional trace choose each possible parity packet (size k, guaranteed contribution c), namely (0,0),(32,0) for B even and (31,10),(63,42) for B odd. The remaining half-slack has total A=(B−k)/2. The spill lemma with D=8 forces outside mass at least Q=16 for A≡1 mod8, 8 for other nonzero residues, and 0 otherwise. Thus −Σs_u W(u)≤36A−32Q−c. This gives C≥m as soon as every feasible packet has that bound <10m+32. The replay checks these integer inequalities for 99≤m≤225; above 225 Fermat's inequality already suffices. These proofs concern local Boolean redundancy, not a global height or simultaneous Frobenius transport.

```js
const pc=x=>x.toString(2).replace(/0/g,"").length;
for(const k of [5,6])for(let neg=0;neg<=k/2;neg++){
 const Z=Array.from({length:64},(_,i)=>i).filter(v=>Array.from({length:k},(_,i)=>(i<neg?-1:1)*((v>>i)&1)).reduce((a,b)=>a+b,0)%3===0);
 const W=Array.from({length:63},(_,j)=>Z.reduce((a,v)=>a+(-1)**(pc(v&(j+1))&1),0)).sort((a,b)=>a-b);
 if(neg===0){if(Z.length!==22||W[0]!==-18||W[1]!==-2)throw Error('exception');}
 else if(-3*W[0]>4*(32-Z.length))throw Error('ordinary');
}
const spill=A=>A%8===1?16:A%8!==0?8:0;
for(let m=99;m<=225;m++){
 const v=(32-m%32)%32,B=32*pc(v)-v;
 if(5*m>=9*B)continue;
 const odd=B&1;
 const G3=odd?4*(B-31)-3:4*B;
 if(G3>=3*(m+1))throw Error('ordinary '+m);
 for(const [k,c] of (odd?[[31,10],[63,42]]:[[0,0],[32,0]])){
  const A=(B-k)/2;if(A>=0&&36*A-32*spill(A)-c>=10*m+32)throw Error('exception '+m);
 }
}
```
