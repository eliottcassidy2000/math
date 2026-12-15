# Actual Berggren ports separate at a computable prime-power depth

The [marked Farey quadrilateral](https://github.com/eliottcassidy2000/math/blob/e0236d32d9b4a9067b0e0355857d8ee9ed4731b2/research/berggren-farey-four-port-fermat-spine-platonic-curvature.md) has four fixed boundary marks. In contrast, the actual parent and three evolving child *values* can collide. [Shannon's residue-prime count](https://github.com/eliottcassidy2000/math/blob/65cae340009d99081f589dcd75d56ef9c94596ee/research/berggren-parent-three-children-exact-residue-collisions.md) asks for four distinct points already modulo p. At higher precision two **double** collisions survive twice as long as the others. The binary chart and these odd-prime charts can be sampled simultaneously by the actual Berggren tree.

Write the four ordered columns as
```
P=(m,n),   A=(2m−n,m),   B=(2m+n,m),   C=(m+2n,n).
```
Their six marked minors, in order PA, PB, PC, AB, AC, BC, are
```
(m−n)^2,   m²−2mn−n²,   −2n²,   −2mn,   −(m²+n²),   n²−m².
```
These directly extend the [three-child Pythagorean minors](https://github.com/eliottcassidy2000/math/blob/931df60c4fe7270cfada0154cbf5215ae621cab9/research/berggren-tetrahedron-child-minors-recover-parent-pythagorean-triangle.md). For primitive columns over Z/p^k, equality of projective points is exactly vanishing of the named minor modulo p^k.

## Odd primes: both depth-two branches matter

Among ((p+1)p^{k-1}) projective classes modulo p^k, the number on which the four points are distinct is exactly
```
(p+1)p^(k−1) − 2 p^floor(k/2) − 4 − χ_p(−1) − χ_p(2).
```
There are two double-root discs, (m/n=1) and infinity: the minors PA and PC are squares up to a unit. At depth k each bad disc occupies (p^{floor(k/2)}) classes. Other vanishing minors on those same discs are simple and thus covered by the double condition. The remaining bad reductions are 0, −1, the roots of (t²=-1) and of ((t−1)²=2). All are simple, distinct across these named equations at odd p, and each has one lift that is still bad at depth k. This gives the formula. The bad proportion drops on the half-speed scale (p^{-\lceil k/2\rceil}), not the simple-root scale (p^{-k}). Neither p=3 nor p=5 has any four-distinct residue chart at depth one, but they have respectively **4 of 12** and **16 of 30** at depth two.

## The two binary charts have different clocks

Restrict to opposite parities, as on the primitive tree. If m is even and n odd, the maximum valuation among the six minors is (1+v₂(m)), from AB. If m is odd and n even it is (1+2v₂(n)), from PC. All the other local minors not named above are odd, apart from the competing PC or AB of smaller valuation. Thus at depth k≥2 the good fraction on the union of the two size-(2^{k-1}) charts is exactly
```
1 − 2^(−(k−1)) − 2^(−ceil((k−1)/2)).
```
At depth one there are no good charts. The first positive fraction is **1/4 at depth three**. This is the literal marked slowdown that a single unlabelled XOR collision cannot record.

## Joint limiting law on the actual tree

Take any product of the prescribed odd prime powers and an optional binary depth. The three Berggren generators act by permutations on the product of these projective classes, keeping the opposite-parity subset at two. The uniform measure is stationary. To prove irreducibility, let A denote the projective map t↦2−1/t and C the translation t↦t+2. Nonnegative powers suffice to realize inverses, since the action on the product is finite. By CRT powers of C isolate translations on any one local factor, and conjugating by A isolates the translated group in the A-chart as well. On an odd factor the finite normalized chart is one translation orbit; its A-image contains all infinite-chart points and overlaps it, since it consists precisely of points whose residue is not 2. The two isolated actions thus reach every odd component from any other. On the binary factor the isolated translations reach every finite-even class; their A-conjugates do the same for the opposite chart. Use a global A once if the binary parity chart has to switch, then finish using the isolated actions. The all-infinite address is fixed by C, so the irreducible finite chain is aperiodic. Therefore a uniform long Berggren word tends to the product of the local uniform laws, and the displayed good fractions multiply for any finite set of chosen depths. This is not a statement about the exceptional Fermat spine as an individual branch.

Archive moves: [Gaussian Farey determinants](https://github.com/eliottcassidy2000/math/blob/edce9d042782c1ee339fcec8bd79480e33591e1e/01-canon/theorems/THM-3333-gaussian-square-farey-pythagorean-triangular-light-cone.md) mark the comparison itself; [the prime-power Fermat neighbor sieve](https://github.com/eliottcassidy2000/math/blob/edce9d042782c1ee339fcec8bd79480e33591e1e/research/fermat-neighbor-sieve-primitive-norm-survivors-and-rung-transport.md) distinguishes local depth from a global branch exclusion; [the four-port parity clutch](https://github.com/eliottcassidy2000/math/blob/3649167a5808803a39d7bdef0c399379861f0b3a/05-knowledge/results/four_vertex_glue_fermat_20261029/README.md) keeps the two binary orientations separate. A direct local replay is below.

```js
function count(p,k){
 const q=p**k, out=[0,0];
 const good=(m,n)=>{
  const v=[[m,n],[2*m-n,m],[2*m+n,m],[m+2*n,n]];
  for(let i=0;i<4;i++)for(let j=0;j<i;j++)if((v[i][0]*v[j][1]-v[i][1]*v[j][0])%q===0)return false;
  return true;
 };
 for(let m=0;m<q;m++)if((p!==2||m%2===0)&&good(m,1))out[0]++;
 for(let n=0;n<q;n+=p)if(good(1,n))out[1]++;
 return out;
}
function chi(a,p){for(let j=1;j<p;j++)if(((j*j-a)%p+p)%p===0)return 1;return -1;}
for(const p of [2,3,5,7,11,17])for(let k=1;k<=4;k++){
 const got=count(p,k).reduce((a,b)=>a+b,0);
 const want=p===2?(k===1?0:2**k-2-2**(k-Math.ceil((k-1)/2))):(p+1)*p**(k-1)-2*p**Math.floor(k/2)-4-chi(-1,p)-chi(2,p);
 if(got!==want)throw [p,k,got,want];
}
```
