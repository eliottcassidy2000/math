# Exact all-moduli certified palette at center 23

The largest density of a square-sum port palette certified by any finite modulus at center 23 is **4183/5390**. It is attained already by a modulus supported on 2,3,5,7,11. This proves optimality of the [stacked construction](https://github.com/eliottcassidy2000/math/blob/d99443ab904d8fe2eda9e37c2b81054f3a875e49/research/square_sum_dyadic_self_coupled_transfer_and_23_palette_20261214.md) among congruence certificates. It does not prove this is the largest density of an actual independent integer port bank.

That construction and reduction show that the desired density is 13/18+A/9, where A is the supremum of palette densities over moduli coprime to 6 at C=23. They also peel off the 5-factor exactly: for any other product of prime powers, its certified density β becomes 2/5+β/5 upon adjoining 5, and no higher 5-power helps. We prove that the supremum without 2,3,5 is exactly 228/539. Thus A=1306/2695 and the displayed total follows.

## A uniform expansion bound for the remaining primes

For a finite (possibly looped) conflict graph G, use a(G)=sup_{S independent} |S|/(|S|+|N(S)|). For any product H of the center-23 conflict graphs modulo powers of primes p≥11,
```
a(H) ≤ 4/11.
```
Here any independent J expands to at least ρ|J| neighbors with ρ=7/4. H also has a conflict permutation, by the [prime-power matching theorem](https://github.com/eliottcassidy2000/math/blob/c6380d5442e2d029771a48f12ef1dbaf27a3c85f/research/square_sum_odd_center_all_moduli_palettes_and_ternary_coupling_20261214.md).

To prove the bound, reduce each local power to its strict graph over F_p (nonzero squares only). The reduction of any independent set is independent in that graph, and every strict neighbor residue lifts to an entire p-adic fiber of neighbors. Therefore local a cannot exceed strict a. For p≥71 the quadratic-character operator bound gives |S|≤2√p+2 and minimum strict degree at least (p−3)/2, as in the prime-power matching theorem. Their ratio gives a≤4/11 for p≥71. The replay below checks the finite primes 11 through 67 at every center residue. The bound is attained by the independent square classes 4,5 at p=11.

For tensorizing the ratio, use [Tóth, §3.2](https://real.mtak.hu/15684/1/ucir.pdf#page=6), which shows a(G×H)≤max(a(G),a(H)) for simple graphs when the ratios are at most 1/2. The same bound for the looped graphs here follows by blowing each vertex up to n clones, a clique for a looped vertex and an independent set otherwise. Between different clusters keep all edges for each original edge. An independent set in a blowup occupies at most one clone from each looped cluster. Its loop-free support S is independent in the original graph, and every neighbor of S contributes its entire n-clone cluster. Thus a of each simple blowup is at most its original a plus O_G(1/n); when S is empty the same estimate follows from the n−1 neighbors inside a chosen clique. A lifted original product independent set uses entire clone fibers and its neighborhood is contained in the lifted original neighborhood. Its ratio therefore cannot decrease. Apply the simple product theorem and send n to infinity. This gives the claimed expansion bound for any finite product.

## The exact 7-chart over an expanding remainder H

Refining the modulus does not change the density of a pulled-back palette, so assume that the 7-power precision is at least 7³. At that precision normalize C=23 to C=1 by a unit square root of 23. Over F_7 the root-square types 0,1,2,4 have weights 1,2,2,2 divided by 7. Within type 1 the comparison after extracting the factor 7 is the O chart of the [previous note](https://github.com/eliottcassidy2000/math/blob/d99443ab904d8fe2eda9e37c2b81054f3a875e49/research/square_sum_dyadic_self_coupled_transfer_and_23_palette_20261214.md#a-separate-exact-one-prime-refinement): it tests whether 7(X+Y) is square, and its central X≡0 fiber reduces to the E chart, testing whether X′+Y′ is square. Denote an arbitrary certified set in the full 7-by-H product by P.

Let U,S,T be the projections of P to H from square types 0,2,4, respectively, and use normalized H sizes. S is independent because type 2 has a nonzero-square self-test. T avoids all H-neighbors of U∪S, because comparisons 4 with 0 and 4 with 2 are nonzero squares mod 7. Type 1 avoids all H-neighbors of S for the same reason. We do not need any constraint between 0 and 2.

Write s=|S|, x=|U∪S|. Using the full permutation of H and the expansion of S, the contributions of types 0,2,4 to seven times the total density are at most
```
|U|+2s+2|T| ≤ 2−2 max(x,ρs)+x+2s ≤ 2+(2−ρ)s .
```
Now take any matched pair of nonzero opposite X residues in the O chart, matching X to −X at the full precision. This is a pair of distinct O coordinates bearing a square sum. At their H fibers let X₁,X₂ be the two selected sets, and J their intersection. They are anticomplete across the pair, so J is independent and X₁∪X₂ avoids N(J). They also both avoid N(S). Moreover J∪S is independent since J avoids N(S). As a result
```
|X₁|+|X₂| ≤ 1−|N(S∪J)|+|J|
            ≤ 1−(ρ−1)s .
```
This uses only the marked matching between O coordinates, not a complete relation at higher precision. The nonzero opposite pairs occupy six of the seven O residue classes, so their contribution to the density within type 1 is at most (3/7)(1−(ρ−1)s).

The remaining central O class has E-type comparisons. Its independence ratio after taking product with H is at most 4/11. Indeed an independent set in the E chart can reduce mod 7 only to 0 and at most one of the three nonresidues 3,5,6: the other nonzero residues fail the strict self-test, and two different listed nonresidues give a nonzero square on addition. If just one residue occurs, its strict neighborhood covers three fibers. If both 0 and a nonresidue occur, their strict neighborhoods cover five. Thus a(E)≤2/7 at every precision, and the same tensor ratio theorem applies.

Putting the four root types together gives
```
7 · density(P) ≤ 2 + (2−ρ)s + 2[(3/7)(1−(ρ−1)s)+(4/77)].
```
The coefficient of s is negative at ρ=7/4: 1/4−9/14<0. It is therefore optimal for this bound to use s=0. It follows that the 7-by-H density is at most (2/7)(1+3/7+4/77)=228/539. This bound also covers omission of 7 because 4/11<228/539. Equality occurs in the already published finite 7-and-11 stack: take all type 4; in type 1 use one side of each nonzero O opposite pair, and in the central O fiber take the independent 11-palette. Thus adjoining any further odd prime to this stack cannot increase the density.

## Exact finite replay for the expansion bound

```js
for(const p of [11,13,17,19,23,29,31,37,41,43,47,53,59,61,67])for(let C=0;C<p;C++){
 const V=Array.from({length:p},(_,i)=>i),sq=[...new Set(V.map(x=>x*x%p))];
 const unit=new Set(sq.filter(x=>x!==0)),w=sq.map(x=>x?2:1);
 const N=sq.map(x=>sq.map((y,j)=>unit.has(((x+y-2*C)%p+p)%p)?j:-1).filter(j=>j>=0));
 const I=sq.map((_,i)=>i).filter(i=>!N[i].includes(i));
 function go(k,S,n){
  if(k===I.length){const U=new Set(S.flatMap(i=>N[i]));const b=[...U].reduce((x,j)=>x+w[j],0);if(7*n>4*b)throw Error([p,C,S,n,b]);return;}
  go(k+1,S,n);const i=I[k];if(S.every(j=>!N[i].includes(j)))go(k+1,[...S,i],n+w[i]);
 }
 go(0,[],0);
}
```

This test may saturate each root-square fiber when it calculates the numerator: roots with the same square have identical strict neighborhoods, and completing an independent fiber cannot reduce the expansion ratio.

## The exact value holds on 36 center classes modulo 9240

The strict expansion calculation for primes 11 through 67 in fact gives a≤4/11 for **every** C residue, not just C=23; the strengthened replay above loops over them all. For primes ≥71 the spectral bound was already uniform in C. Thus the same proof gives the exact density 4183/5390 for every fixed positive C with
```
C ≡ 23 mod 24,
C mod 5  in {2,3},
C mod 7  in {1,2,4},
C mod 11 in {0,1,3,4,5,9}.
```
The 5-chart allows either nonzero class as explained in the stacked proof, and the 7-chart scales any nonzero square center to 1. At prime 11 the last table gives four-root certificates by selecting the following two square values:
```
C mod 11:    0     1     3     4     5     9
squares:    3,5   4,5   1,4   5,9   3,9   1,3.
```
Thus every step of the center-23 proof and attainment applies. The CRT count is 2·3·6=36 classes modulo 24·5·7·11=9240.

## Direct check of the 5-by-49-by-11 bank at C=23

The square root of 23 mod 49 can be chosen as 11, whose inverse is 9. The following replay checks all 1,705,636 ordered pairs of the finite auxiliary bank, including self-pairs.
```js
const M=2695, m=(x,n)=>(x%n+n)%n, S=[];
for(let t=0;t<M;t++){
 const x=m((9*t)**2,49), j=(x-1)/7;
 const P=x%7===4 || (x%7===1 && ((j>=1&&j<=3) || (j===0&&[4,5].includes(t*t%11))));
 if(t*t%5===4 || (t*t%5===0&&P))S.push(t);
}
const Q=new Set(Array.from({length:M},(_,t)=>t*t%M));
if(S.length!==1306||S.some(a=>S.some(b=>Q.has(m(a*a+b*b-46,M)))))throw Error("certificate");
```
