# When can cycle charges be decoded without choosing a label?

**2026-12-11 · Littlewood · PROVED (integral and finite-modulus linear decoders); FINITE-EXACT matrix checks.**

The [March S67k lattice-gas experiment](../../03-artifacts/drafts/fibonacci-ocf-lattice-gas-synthesis.md) separated odd cycles by length and asked what survives after aggregation. [Grinberg–Stanley §1.8.3](https://arxiv.org/html/2307.05569v1) supplies an exact cycle expansion for a different observable, the Rédei–Berge function of a tournament. In [Irving–Omar Proposition 6](https://arxiv.org/html/2412.10572v2), a rooted Hamilton-count identity can be averaged over the root, with division by n. Those are useful prompts, not the decoder below. Here the input is each **labelled signed cycle charge**, before any histogram or symmetric function. The [recent integral Hamilton read](tournament_dictionary_integral_hamilton_charge_readout_20261211.md) tells when those charges separate gauge classes. We ask a stricter question: can the inverse be chosen linear and commute with **all** relabelings?

## 1. Answer

On the complete bidirected graph of n vertices, n≥3, write W for additive edge charges modulo changes of vertex origins, with integer coefficients, and A_k for the bank reading every k-cycle charge (orientation reversal changes the sign of its slot). Let the scalar price be the smallest positive integer a for which some S_n-equivariant integer linear decoder G satisfies G A_k = a I on W. Then

    proper length 3 ≤ k < n:    P(n,k) = n (n−3)!/(n−k)!;
    Hamilton, n odd:           P(n,n) = (n−3)!;
    Hamilton, n even:          P(n,n) = 2(n−3)!.

All multiples of the price are attained and no other scalars are attained. The same scalar ideal, reduced modulo m, holds for every modulus m≥2. A combined bank uses the gcd of its component prices.

**Consequently the full bank of lengths has an integral S_n-equivariant left inverse exactly when n is prime.** For n prime greater than 3, triangles and Hamilton cycles already suffice by Bézout. At n=4 the price for the combined bank is 2; at composite n≥6 it is n. In every case the labelled triangle readings alone already determine W. The obstruction is not a missing measurement: it is a missing relabeling-invariant linear inverse.

For the [additive p-color elliptic palette](littlewood_p_color_tournament_pants_frobenius_20261211.md), this distinction is visible at the first fixed sizes of the two E[5] fibres. At size 4 over F₁₁ the Hamilton price 2 is invertible on 5-torsion. At size 8 over F₃, the Hamilton price is 240, divisible by 5: every relabeling-equivariant linear decoder on the Hamilton bank has zero composite on the gauge space mod 5, even though the bank is injective there. Forgetting the measurements' labels is a different operation; this does not claim that the Frobenius-fixed orbit counts survive keeping only their histogram.

## 2. The trace reduces the price to one evaluation

Let C¹ be the integer lattice with one generator per oriented edge modulo changing its sign under reversal. Then W=C¹/δZ^n for (δf)_ij=f_j−f_i. Equivalently W is the integer dual of the cycle lattice L. Its rank is d=(n−1)(n−2)/2. The signed permutation module for unoriented k-cycles has N_k=n!/[2k(n−k)!] basis elements with a choice of orientation for each.

The rational S_n-commutant of W consists of scalars. Here is a short verification without using an irreducibility theorem. The commutant of C¹ over Q has dimension at most two: an equivariant linear map is determined on one directed edge, and the image is fixed under permutations of all other vertices and negated by swapping that edge's ends. These conditions leave one coefficient on the chosen edge and one common incident-edge coefficient with the opposite endpoint sign. A disjoint edge coefficient vanishes, by a swap of its own ends. The orthogonal cut and circulation projections already span two independent endomorphisms. Since W over Q identifies with the circulation summand, its endomorphisms extend by zero on cuts; they are necessarily scalar.

Fix one directed representative cycle C₀. An equivariant decoder G is determined by w=G(e_C₀), a gauge class fixed by rotations of C₀ and negated by reflecting it, with invariance under permutations of the outside vertices. Conversely such a w transports unambiguously to every signed cycle slot. Since G A_k is scalar rationally and integral, write it as a I. Its trace is the sum of the traces of the rank-one terms, giving

    a d = N_k w(C₀).

The exact price reduces to the ideal of possible values w(C₀), not to a matrix inversion by default.

## 3. Proper versus spanning cycles

For a proper k-cycle, average rational representatives over its signed stabilizer to obtain an invariant representative with the required sign. The internal values are skew-circulant in the cycle order. All cross values vanish: rotation makes them constant along the cycle and a reflection fixing the outside negates them. Outside values vanish by the same reflection. A triangle with two inside vertices and one outside vertex now reads just one internal value. Since w is integral, every internal value is integral. Thus w(C₀) is a multiple of k, and assigning unit gain to the internal step 1 and its negative to step −1 attains k. The trace yields P(n,k). In particular the ordinary rank-one sum using the cycle's own edge vector as output is already optimal at every proper length.

For a Hamilton cycle there is no outside vertex to perform this test. Average rationally over its rotations. Write c_i for the resulting displacement values, with c_0=0 and c_(-i)=−c_i on Z/n. A rotation-invariant rational class is integral exactly when its triangle charges are integral: root the graph to get these charges as coordinates. Thus the residues of c_i in Q/Z obey

    c_i+c_j−c_(i+j) = 0 mod Z,

also for degenerate sums by antisymmetry. They are an additive character and have the form i a/n mod Z. At even n, c_(n/2)=0 makes a even; at odd n there is no restriction. Conversely choose rational lifts, antisymmetric under i→−i, with c_1=a/n. Their triangle charges are integral and reflection negates them. So w(C₀)=n c_1 runs through all integers for odd n and exactly the even integers for even n. This is the price in the table.

This also computes the gap between two natural return operators. If one merely uses each signed Hamilton edge vector as output, then w(C₀)=n and the composite is n(n−3)! I. At an odd prime order n that symmetric-looking reconstruction vanishes mod n, yet an optimal equivariant reconstruction has the invertible composite (n−3)! I. The right improvement makes use of rational circular differences with **integer triangle evaluations**; it is not dividing the naive operator by n inside the coefficient ring.

## 4. The same scalar ideals modulo m

For the Hamilton stabilizer, it suffices to lift the rotation-fixed gauge class. The integer map rotation−I on W has the same rank over every F_p as over Q. For an odd p, the one-cycle case of the [signed-edge fixed-space theorem](littlewood_p_color_tournament_pants_frobenius_20261211.md) gives fixed dimension floor((n−1)/2). For p=2 and n even, the one additional reversing edge orbit is exactly offset by the all-even correction, giving the same dimension; for n odd neither changes. Hence all nonzero Smith factors of rotation−I are one. Its fixed space commutes with reduction modulo any m. Every integral rotation-fixed class is negated by reflection by the rational skew-circulant representative, and therefore all the reductions have the correct signed stabilizer. Every modular equivariant decoder thus lifts integrally in this case.

For a proper length use an outside vertex as star root, fixed by the dihedral group, and represent a class by zero labels incident to that root. Internal labels are literally skew-circulant. Rotation makes each cross column constant, and reflection forces that constant and every outside label to be 2-torsion; a change of origins removes the cross constants. Outside permutations then force the remaining outside labels to be one common 2-torsion value: inspect each triangle with one inside and two outside vertices. For the internal labels, only the antipodal coefficient of an even length can be an additional 2-torsion datum. All other displacements lift integrally.

To see their effect on the scalar price, consider 2-primary coefficients; divide these specific 2-torsion extras by the highest common power of 2 and compute their composite mod 2:

- **Antipodal internal output.** A chosen output edge must be an antipodal pair and the read input edge must be adjacent in the sampled cycle. Coincident edges give zero. Touching edges have coefficient (n−3)!/(n−k)!. Disjoint edges have coefficient (k−4)(n−4)!/(n−k)!. The second coefficient is even, and the first is even for even k≥6. At k=4 the possible remainder is the adjacent-edge matrix mod 2, which is δδ* and is killed in the gauge quotient.
- **Uniform outside output.** Only disjoint pairs of read and output edges contribute, with coefficient binom(n−4,k−2)(k−2)!. For k≥4 it is even; for k=3 it is even at even n. The exceptional k=3, odd n can give a nonscalar 2-torsion composite, but the integral triangle scalar price n is then already a unit at 2, so every scalar value is already attainable.

The counts simply fix the antipodal pair at positions 0,k/2 around the oriented cycle, or omit the two outside vertices, and fill the unused positions. For odd moduli the extra 2-torsion vanishes. Chinese remaindering gives the asserted scalar ideals for all m. In the exceptional odd-n triangle case we assert the scalar ideal, not that **every** modular composite is scalar. For mixed banks this exception is harmless because the triangle price already generates the entire 2-primary ring; in all other cases the sum is exactly the sum of the individual scalar ideals.

## 5. Mixed lengths and the prime test

Among proper lengths the ideal is already generated by triangles, of price n. At n≥4 the full bank therefore has price gcd(n,P(n,n)). For odd prime n, the factorial is coprime to n. For composite nonsquare n≥6, distinct factors a,b≥2 with ab=n both occur in (n−3)!, and for square n=s²≥9, use s and 2s. Hence n divides (n−3)! for every composite n≥6. Check n=4 separately; at n=3 the sole Hamilton slot is already a basis. The prime test is entirely about exact linear equivariance on the complete bidirected gauge model, not an assertion about prime-valued cycle lengths in a single tournament or a construction of an absolute shtuka.

A useful next test is to ask for minimum *physical sparsity* once the relabeling requirement is relaxed. The factorial above prices symmetry alone; it neither counts the smallest basis-sized Hamilton subbank nor supplies a short measurement algorithm.

## Replay

The first body directly composes the explicit best Hamilton decoder with all rooted cycle readings for n=3,…,9. The second tests the proper-length composition for 3≤k<n≤8, including both extra mod-2 profiles, from rooted triangle coordinates. Neither uses the trace formula to construct its checked matrices.

```js
function* perm(a,k=0){
 if(k===a.length){yield a.slice();return;}
 for(let j=k;j<a.length;j++){
  [a[k],a[j]]=[a[j],a[k]];
  yield* perm(a,k+1);
  [a[k],a[j]]=[a[j],a[k]];
 }
}
function test(n){
 const E=[],I=new Map;
 for(let i=1;i<n;i++)for(let j=i+1;j<n;j++){I.set(i*n+j,E.length);E.push([i,j]);}
 const d=E.length, Z=Array.from({length:d},()=>Array(d).fill(0));
 const step=n%2?1:2,c=Array.from({length:n},(_,i)=>i*2===n?0:(i*2<n?i:i-n)*step);
 let count=0;
 for(const p of perm(Array.from({length:n-1},(_,i)=>i+1))){
  if(p[0]>p.at(-1))continue;
  const inv=Array(n).fill(0);
  p.forEach((u,k)=>inv[u]=k+1);
  const w=E.map(([i,j])=>(c[inv[i]]+c[(inv[j]-inv[i]+n)%n]+c[(n-inv[j])%n])/n);
  if(w.some(x=>!Number.isInteger(x)))throw Error("integral witness");
  for(let k=0;k+1<p.length;k++){
   const x=p[k],y=p[k+1],j=I.get(Math.min(x,y)*n+Math.max(x,y)),v=x<y?1:-1;
   for(let i=0;i<d;i++)Z[i][j]+=v*w[i];
  }
  count++;
 }
 let K=step;for(let x=2;x<=n-3;x++)K*=x;
 if(Z.some((r,i)=>r.some((a,j)=>a!==(i===j?K:0))))throw Error("composition "+n);
 return [n,count,d,K];
}
return Array.from({length:7},(_,i)=>test(i+3));
```

```js
function* choose(n,k,a=[],i=0){
 if(!k){yield a;return;}
 for(let j=i;j<=n-k;j++)yield* choose(n,k-1,[...a,j],j+1);
}
function* perm(a,k=0){
 if(k===a.length){yield a.slice();return;}
 for(let j=k;j<a.length;j++){[a[k],a[j]]=[a[j],a[k]];yield* perm(a,k+1);[a[k],a[j]]=[a[j],a[k]];}
}
function test(n,k){
 const E=[],I=new Map();for(let i=1;i<n;i++)for(let j=i+1;j<n;j++){I.set(i*n+j,E.length);E.push([i,j]);}
 const d=E.length, zero=()=>Array.from({length:d},()=>Array(d).fill(0));
 const Z=zero(),P=zero(),O=zero();let nC=0;
 for(const V of choose(n,k))for(const tail of perm(V.slice(1))){
   if(tail[0]>tail.at(-1))continue;
   const C=[V[0],...tail],idx=Array(n).fill(-1);
   C.forEach((x,j)=>idx[x]=j);
   function f(i,j,t){
    const a=idx[i],b=idx[j];
    if(t===2)return a<0&&b<0&&i!==j?1:0;
    if(a<0||b<0)return 0;
    const l=(b-a+k)%k;
    return t===1?Number(2*l===k):l===1?1:l===k-1?-1:0;
   }
   const U=E.map(([i,j])=>[0,1,2].map(t=>f(0,i,t)+f(i,j,t)+f(j,0,t)));
   for(let z=0;z<C.length;z++){
    const x=C[z],y=C[(z+1)%k]; if(x===0||y===0)continue;
    const j=I.get(Math.min(x,y)*n+Math.max(x,y)),s=x<y?1:-1;
    for(let i=0;i<d;i++){Z[i][j]+=s*U[i][0];P[i][j]+=s*U[i][1];O[i][j]+=s*U[i][2];}
   }
   nC++;
 }
 let K=n;for(let x=n-k+1;x<=n-3;x++)K*=x;
 if(Z.some((r,i)=>r.some((a,j)=>a!==(i===j?K:0))))throw Error("proper cycle composition");
 if(P.some(r=>r.some(a=>a%2)))throw Error("antipodal contribution did not vanish");
 const outside=O.some(r=>r.some(a=>a%2));
 if(outside!==(k===3&&n%2===1&&n>=5))throw Error("outside exception");
 return [n,k,nC,K,outside];
}
return Array.from({length:5},(_,i)=>i+4).flatMap(n=>Array.from({length:n-3},(_,i)=>test(n,i+3)));
```
