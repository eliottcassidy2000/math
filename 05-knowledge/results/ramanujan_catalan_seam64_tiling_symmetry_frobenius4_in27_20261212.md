# Six seam bits, six tournament chords, and the 4-in-27 cubic read

December 12, 2026. Two connections are exact, and their boundaries matter.

1. The 64 marked order-five tilings and 64 binary seam population masks carry the same six-coordinate edit cube. Of its 46,080 isometries only **two** descend to ordinary tournament isomorphism classes. In particular a three-cycle of the seam types cannot descend, under any cube identification.
2. For the cubic x³−x+1, whose discriminant is 4−27=−23, the four elliptic two-torsion points can be modeled by a **marked induced four-vertex tournament inside Paley(27)**. Counting all choices of a fourth vertex fixed by Frobenius generalizes to an exact elliptic trace formula.

## 1. The 64-state dictionary and its symmetry boundary

Read the [archived marked-path transport](https://github.com/eliottcassidy2000/math/blob/1edf703d7d16ae4032e575e6890aab8464df7ef4/05-knowledge/results/metagraph_transport_and_even_graph_coordinates_20261203/README.md) with path 0→1→2→3→4 fixed. Its six free chords are (0,2),(0,3),(0,4),(1,3),(1,4),(2,4). Label its four intervening path steps 0,…,3. The chord (i,j) corresponds to the tetrahedral edge {i,j−1}; every tetrahedral edge appears once.

From the [physical two-level seam theorem](ramanujan_erdos151_full_seam_physical_all_two_level_populations_20261212.md), the three double words ABC, BCA, CAB attach respectively to the three singleton pairs (ACB,BAC), (BAC,CBA), (ACB,CBA). Interpret the singleton types as the edges of a base triangle so the three pairs intersect at its three distinct vertices. Place each double on the spoke from an apex to the corresponding intersection. After choosing an identification of the four tetrahedral vertices with path steps, changing one population level is exactly one chord flip. XOR and Hamming distance are transported. The root and the identification are extra data, not ordinary tournament invariants.

The three singleton types rotate together with the three double types under cyclic relabeling of the seam parts. That order-three action is intrinsic on the marked seam. In contrast, the complete size-five enumeration gives 12 ordinary tournament classes with fiber sizes 1,1,1,1,3,5,5,5,9,9,11,13. We tested all 6! coordinate permutations and 2⁶ translations of the cube, asking whether the map sends each entire isomorphism fiber to another. Only the identity and chord reversal (i,j)↦(4−j,4−i) pass. The latter is relabeling the reversed path **and** taking tournament converse, so it permutes classes; only the identity fixes all classes. This distinguishes the underlying marked cube from the quotient even after arbitrary choices of origins and coordinate labels. An order-three action cannot descend because the complete group of descending cube actions has order two.

There is a second marked compression, suggested by Nemenyi: count the high edges in each of the three opposite tetrahedral pairs. This gives 3³=27 ternary states. The six potential sampling failures in [Shannon's corner census](https://github.com/eliottcassidy2000/math/blob/1da7e433e4f601bd534d082e75415b18b5038305/05-knowledge/results/shannon_erdos151_full_seam_exact_corner_sampling_envelope_20261212.md) are the proper nonempty spoke subsets, so the ternary sums alone lose the failure predicate. These numerical 27 states are not automatically Paley(27): the coordinate swap symmetry has an involution, but an involution of a finite tournament would swap an arc with its reverse. In particular there is no equivariant ordinary tournament for the full coordinate permutation action on those 27 states.

## 2. A Frobenius-marked order-four subtournament

Let p be a prime congruent to 3 modulo 4 and f(X)=X³+aX+b be irreducible over F_p. Let r, s=r^p, t=r^(p²) be the roots in F_(p³). Use x→y when y−x is a nonzero square to orient the Paley tournament on that field. Frobenius preserves the orientation and cycles r,s,t, so they form a directed triangle. A finer oriented read is
```text
D = (s−r)(t−s)(r−t) = Norm(s−r) in F_p,
D² = −4a³−27b²,
r→s iff D is a square in F_p.
```
The last equivalence follows by exponentiation in the norm. This uses the **Frobenius-ordered square root** of the discriminant, not just its squareclass, which is already trivial for an irreducible cubic over a finite field. Replacing x by −x takes the cubic with b to the cubic with −b and reverses the tournament orientation, so the two signs occur equally often. There are (p²−1)/3 such depressed irreducibles for p≠3: trace zero leaves p² elements of F_(p³), intersects the base field at 0, and groups the rest into triples. For p=3 the intersection has three elements and the count is two.

For each fixed vertex u in F_p, the three arcs joining u to the roots agree by Frobenius. The exact sign is
```text
Norm(r−u) = −f(u), so u is a source to the root triangle iff f(u) is a nonsquare.
```
Over the splitting field the four points of E[2] for E:y²=f(x) are O,(r,0),(s,0),(t,0). Map O to the marked vertex u and the other three points to r,s,t. This is a Frobenius-equivariant embedding of the four-point set as an induced tournament. Its orientation comes from the Paley carrier, not from the abstract two-torsion group. It cannot be the strong order-four tournament: the fourth vertex is always a source or sink. Using the point count from y²=f(x), the numbers of source and sink choices are exactly
```text
sources=(p+a_p(E))/2, sinks=(p−a_p(E))/2.
```
Thus **the difference of marked four-vertex extension counts is the elliptic trace**.

At p=3 take f=X³−X+1. Its three roots have r^3=r−1; the forward Frobenius step is against the directed triangle. All three base-field vertices are sinks, giving a_3=−3. In particular choose u=0. Negating the roots gives X³−X−1 and makes the same three fixed vertices sources. This realizes orders 4 and 27 with actual induced arcs. It is different from trying to orient the four elements of F₄ compatibly with its nontrivial Frobenius involution, which is impossible by the swapped-arc test.

## 3. What this extends from Catalan

The [archived marked-root cover](https://github.com/eliottcassidy2000/math/blob/1edf703d7d16ae4032e575e6890aab8464df7ef4/01-canon/theorems/THM-3555-catalan-thickening-universal-cubic-root-cover.md) identified the Catalan collision fiber with X³−X, whose roots −1,0,1 are rational and whose discriminant is 4. Over F₃ this is the Frobenius-fixed triangle in Paley(27). Changing the constant from 0 to ±1 creates the two nontrivial Frobenius-triangle orbits just described, with discriminant −23 over the integers. This is a literal deformation of the archive's cubic fiber, not an analogy between the numbers 4 and 27 alone. More generally, for p≡3 mod 4 the split fiber −1,0,1 is a Paley cycle exactly when 2 is a nonsquare, i.e. p≡3 mod 8; its discriminant stays 4 in both cases.

In the usual short Weierstrass coefficients the cubic expression is 4a³+27b² (rather than 27b unless b already names a squared quantity). The exact cube-square normalization is
```text
432(4a³+27b²)=(12a)³+(108b)².
```
The factor 432 is the smallest positive integer for which 4 times the factor is a cube and 27 times the factor is a square; the congruences of the 2- and 3-valuations force 16·27. The normalization preserves a scaled gap, not the unit gap of [Mihăilescu's theorem](https://doi.org/10.1515/crll.2004.048). As a control, on the subfamily a=−u² and b=v³ with u,v positive, the unscaled expression is (3v²)³−(2u³)². It cannot have absolute value 1: the unique proper-power gap 9−8 would require square base 3 and cube base 2, which these congruences forbid. No new assertion about general Mordell gaps, Catalan's proof, or Chan–Pak follows.

There is also a direct unit-gap specialization on a different coefficient slice. As [Shannon's contemporaneous discriminant note](https://github.com/eliottcassidy2000/math/blob/c684d4f4ed7a9e34550065b4325b1b77cc08ce20/05-knowledge/results/shannon_six_bits_tournament_seam_catalan_discriminant_20261212.md) points out, a=−3u,b=2v makes the cubic expression 108(v²−u³), so (u,v)=(2,3) gives f=X³−6X+6 of discriminant −108. Our fourth-vertex read applies at p=7: the successive values over 0,…,6 are 6,1,2,1,4,3,4 with no zero, so the roots are irreducible and form a cyclic triple in Paley(343). There are exactly two Frobenius-fixed source extensions (vertices 0,5) and five sink extensions, so its elliptic trace at 7 is −3. The Catalan unit gap here is on the coefficient slice, not a numerical equality of the two tournament orders.

## Exact replays

First script checks 64 orientations against all 120 vertex labelings and all 46,080 marked cube isometries. Second checks 2,026 irreducible cubics, the oriented norm identity and 77,886 fourth-vertex incidences, for p=3,7,11,19,23,31,43,47.

```js

const perms=A=>A.length?A.flatMap((a,i)=>perms(A.filter((_,j)=>j!==i)).map(b=>[a,...b])):[[]];
const I=[0,1,2,3,4], V=perms(I), P=[];
for(let i of I)for(let j of I)if(j>=i+2)P.push([i,j]);
const classOf=[];
for(let m=0;m<64;m++){
 const bit=(i,j)=>{if(i>j)return 1-bit(j,i);const k=P.findIndex(([a,b])=>a===i&&b===j);return k<0?1:1-(m>>k&1);};
 classOf[m]=Math.min(...V.map(v=>{let f=0;for(let i of I)for(let j=i+1;j<5;j++)f=(f<<1)|bit(v[i],v[j]);return f;}));
}
const Q=Array.from({length:64},(_,i)=>i), ag=[];
let broad=0;
for(let p of perms([0,1,2,3,4,5]))for(let mask of Q){
 const push=m=>p.reduce((s,j,i)=>s|((m>>i&1)<<j),0)^mask, F=new Map(),G=new Map();let ok=true;
 for(let m of Q){let a=classOf[m],b=classOf[push(m)];if(F.has(a)&&F.get(a)!==b||G.has(b)&&G.get(b)!==a){ok=false;break}F.set(a,b);G.set(b,a);}
 if(ok){broad++;ag.push({p,mask,fix:[...F].every(([a,b])=>a===b)});}
}
const sz={};for(let m of Q)sz[classOf[m]]=(sz[classOf[m]]??0)+1;
if (Object.keys(sz).length!==12||broad!==2||ag.some(x=>x.mask)||ag[1].p.join()!=="5,4,2,3,1,0"||ag.filter(x=>x.fix).length!==1)throw Error("quotient");
console.log("64 tile masks, 12 classes, 2 quotient isometries");
```

```js

const mod=(x,p)=>(x%p+p)%p, z=[0,0,0], one=[1,0,0], r=[0,1,0];
let tested=0;
const totals=[];
for(let p of [3,7,11,19,23,31,43,47]){
 const plus=(u,v)=>u.map((a,i)=>mod(a+v[i],p)), dif=(u,v)=>u.map((a,i)=>mod(a-v[i],p));
 const mul=(a,b,u,v)=>{
  const w=[0,0,0,0,0];
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)w[i+j]+=u[i]*v[j];
  for(let i=4;i>=3;i--){w[i-2]-=a*w[i];w[i-3]-=b*w[i];}
  return w.slice(0,3).map(t=>mod(t,p));
 };
 const pow=(a,b,u,k)=>{let s=one;for(;k;k=Math.floor(k/2),u=mul(a,b,u,u))if(k%2)s=mul(a,b,s,u);return s;};
 const eq=(u,v)=>u.every((a,i)=>a===v[i]);
 let plusN=0,minusN=0;
 for(let a=0;a<p;a++)for(let b=0;b<p;b++){
  if(Array.from({length:p},(_,x)=>x).some(x=>mod(x*x*x+a*x+b,p)===0))continue;
  const s=pow(a,b,r,p),t=pow(a,b,s,p), ds=dif(s,r);
  if(!eq(plus(plus(r,s),t),z)||!eq(pow(a,b,t,p),r))throw Error("Frobenius");
  const N=mul(a,b,mul(a,b,ds,dif(t,s)),dif(r,t));
  if(N[1]||N[2]||mod(N[0]**2+4*a**3+27*b*b,p)!==0)throw Error("discriminant");
  let sum=0, sources=0;
  for(let x=0;x<p;x++){
   const value=mod(x*x*x+a*x+b,p);
   const chi=pow(a,b,[value,0,0],(p-1)/2)[0];sum+=chi===1?1:-1;
   const edgeSign=pow(a,b,dif(r,[x,0,0]),(p**3-1)/2)[0];
   if(edgeSign===1)sources++;
   if((chi===1)===(edgeSign===1))throw Error("apex sign");
  }
  if(2*sources!==p-sum)throw Error("trace");
  const e=pow(a,b,ds,(p**3-1)/2), e0=pow(a,b,N,(p-1)/2);
  if(!eq(e,e0)||!eq(pow(a,b,dif(t,s),(p**3-1)/2),e)||!eq(pow(a,b,dif(r,t),(p**3-1)/2),e))throw Error("arcs");
  if(p===3&&(a!==2||mod(e[0]+b,p)!==0))throw Error("F27");
  if(e[0]===1)plusN++;else if(e[0]===p-1)minusN++;else throw Error("sign");
  tested++;
 }
 const expected=p===3?2:(p*p-1)/3;
 if(plusN!==expected/2||minusN!==expected/2)throw Error("count");
 totals.push([p,plusN,minusN]);
}
console.log(tested,totals);
```
