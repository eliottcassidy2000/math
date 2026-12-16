# Collatz receipts: aliquot scaling error and the resonant 19-table seam

There are two different twenties in the archive. The [20-shortcut dyadic–ternary compiler](https://github.com/eliottcassidy2000/math/blob/9bfcc2dae97ba12b9599eb3de2b6a5a3f7776b03/research/collatz-bidirectional-receipt-compiler-through-twenty.md) supplies actual links to smaller seeds by keeping one marked integer, a residue guard and the full integer carry. The [aliquot signed hexad lift](https://github.com/eliottcassidy2000/math/blob/00a9cd483df892195f0bbb9219d0ddb23e54a188/05-knowledge/results/aliquot_signed_hexad_parity_lifts_20261209/README.md) realizes a particular finite permutation with a length-20 word. The two constructions need different audits: a finite action does not certify an integer meeting or descent.

## 1. The signed offsets and the exact aliquot carry

For odd c let T_c be the shortcut map with odd numerator 3x+c. For every integer x,
```
T_c(c x) = c T_1(x).
```
Dividing by two commutes with odd signed scaling and parity is preserved. The word `110` on its legal cylinder has T_c^3(x)+5c=(9/8)(x+5c), so its fixed address is −5c. For c=−1,5,−7 the three centers are 5,−25,35. These are conjugate marked packets, not successive states of a single orbit. This is complementary to the [signed-six stencil](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/05-knowledge/results/four_vertex_pentagon_quartet_atlas_20261206/SIGNED-SIX.md): there an offset change can move into the input **for one numerator**, but the subsequent valuations differ. Here the same entire itinerary transports only because the input and offset are scaled together.

Write A(n)=σ(n)−n for the aliquot map. The analogous scaling square never commutes for an integer multiplier q>1: every proper divisor d of n contributes qd to A(qn), and 1 is an additional proper divisor of qn. There is also an exact defect. With n=p^a m, p∤m, and e≥1,
```
A(p^e n) − p^e A(n) = σ(p^(e−1)) σ(m).
```
Subtract the geometric sums σ(p^(a+e)) and p^e σ(p^a); the remainder is σ(p^(e−1)). In particular the 5 and 7 marks give a literal mixed divisor receipt. With Δ_q=A(qn)−qA(n) and m the part of n prime to 35,
```
Δ_35 − 5Δ_7 − 7Δ_5 = σ(m).
```
For n=20 the three defects (Δ_5,Δ_7,Δ_35) are (7,42,266); the leftover 7 is σ(4). This is in the same spirit as the [marked aliquot divisor square](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/05-knowledge/results/marked_24_fork_aliquot_and_signed_hinge_20261207/README.md), but subtracts the actual scaling contribution first. So a Collatz receipt scales exactly across these offset charts; substituting an aliquot arrow requires this extra integer carry. No closure follows from the old signed projector alone.

## 2. The square-sum clock differs from the table gcd by one factor of 19

In the signed table chart M=4n+s (s=±1), one legal `110` block sends 8M' to 9M+19s. For h consecutive legal blocks put D=9^h−8^h. Since M is odd,
```
gcd(M,M_h)=gcd(M,19D).
```
If h is even, the two *specific* numbers 9^h and 8^h are square shells, with roots 3^h and 2^(3h/2). In the [archived square-sum reflection chart](https://github.com/eliottcassidy2000/math/blob/00a9cd483df892195f0bbb9219d0ddb23e54a188/05-knowledge/results/simplex_tournament_mod18_20261205/SQUARE-SUM-COLLATZ-TABLES.md), composing their two reflections modulo M gives translation by D. Its permutation has exactly gcd(M,D) orbits. Thus the Collatz common quotient size is *either equal to the square-shell orbit count or exactly 19 times it*: the latter holds iff v₁₉(M)>v₁₉(D). At two blocks the squares are 64 and 81, with difference 17; the table gcd instead reads gcd(M,323). This is an exact comparison of modular readouts, not a square-sum walk lifted to an integer Collatz orbit.

## 3. A resonant cross-arm seam can be invisible on one sign and visible on the other

Extend the [two-arm 19 seam](https://github.com/eliottcassidy2000/math/blob/d902da1e06afb9dd35bc995545dce4525fb8925d/research/collatz-table-overlap-along-arcs-and-the-mod19-seam.md): choose two actual marked starts having x+5s=q(y+5s), with q≥2 integer, and retain only their shared legal fast blocks. Such aligned blocks of arbitrary finite length exist by adding sufficient powers of 2 to y+5s. At each boundary the larger table address is N=qM+C, where C=19s(q−1); write g=gcd(M,C)=gcd(M,N). For sufficiently large M we have N≥M. With least nonnegative physical entries and a,b in [0,M−1], equal entries in the two tables are exactly the layers
```
jL ≤ ab < jL+M,    L=MN/g,
j=0,…,floor((M−1)^2/L).
```
Every listed layer is nonempty: for j>0 use a=M−1 and b=ceil(jL/(M−1)); for j=0 use the origin. As M grows with q,g fixed, the quotient (M−1)^2/L approaches g/q. If g/q is not integral, the layer count stabilizes at 1+floor(g/q). If g/q is integral, q divides C and must be 19. Then the two signs approach that integer from opposite sides: the sign of the deviation is the sign of q−(2q+C)M. The stabilized count is g/19 on the plus rail and 1+g/19 on the minus rail.

In particular take q=19. Its allowed gcds divide the odd part 171=9·19. After the first fast block the 3-part vanishes, since 8M'≡19s (mod 3); the 19-part is sticky since M'≡13M mod 19. Thus after that block, when the seam g=19 is present, the plus rail has **only the unwrapped layer**, while the minus rail has **two layers** for M≥57. Actual examples at the first block boundary are (M,N)=(1349,25973) plus and (1387,26011) minus. Both have the same gcd 19. No extra actual meeting is implied for these q=19 arms.

The general time read is also explicit: for an odd prime power p^e|C with p≠3, center X=M+19s and multiply by (9/8)^h. The layer gcd is divisible by p^e at time h iff (9/8)^h X≡19s mod p^e. If e>v_p(19) and v_p(X)=v_p(19)=d, divide both sides by p^d; the solutions are either absent or one phase modulo ord_(p^(e−d))(9/8). If those valuations do not match, there are no solutions. For e≤v_p(19) the test is constant in h. The prime 3 is lost after the first block. Joint phases are simultaneous congruences, not independent choices in time.

The 20-step descent compiler uses only dyadic and ternary cylinders on its marked seed. Adding a mod-19 test on that seed (or on an invertible affine table read of it modulo 19 after a fixed word) divides each existing compiler class into nineteen equal-density subfamilies. It does not, by itself, turn a double miss into a receipt. This explains exactly why the third-prime seam can add geometry while leaving proven coverage unchanged unless a new integer inequality or joining word is supplied. The factor 19 in the table's affine offset comes from the change to signed table addresses; the 9/8 fast block itself is the dynamical multiplier, not a count of layers.

## Exact checks

```js
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a;};
const mod=(a,m)=>(a%m+m)%m;
const S=n=>{let v=0n;for(let d=1n;d*d<=n;d++)if(n%d===0n)v+=d+(d*d===n?0n:n/d);return v;};
const aq=n=>S(n)-n;
const delta=(p,n)=>aq(p*n)-p*aq(n);
let achecks=0, cellchecks=0, squarechecks=0;
for(let n=1n;n<=250n;n++){
  let x=n;while(x%5n===0n)x/=5n;while(x%7n===0n)x/=7n;
  if(delta(35n,n)-5n*delta(7n,n)-7n*delta(5n,n)!==S(x))throw Error('aliquot');
  achecks++;
}
for(const s of [1n,-1n]){
 const start=19n*(64n-s),M=(9n*start+19n*s)/8n,N=19n*M+342n*s,L=M*N/gcd(M,N);
 if(gcd(M,N)!==19n||((M-1n)**2n/L+1n)!==(s===1n?1n:2n))throw Error('resonance');
 let masks=new Set();
 // Include an actual product from the first available row of each layer.
 for(let j=0n;j*L<=(M-1n)**2n;j++){
   const a=M-1n,b=j? (j*L+a-1n)/a:1n;
   if(a*b%M!==a*b%N||b>=M)throw Error('layer witness');
   masks.add(j);
 }
 for(let a=1n;a<=M-1n;a+=17n)for(let b=1n;b<=M-1n;b+=19n){
  const t=a*b;if((t%M===t%N)!==(t%L<M))throw Error('cell');cellchecks++;
 }
 for(let h=2n;h<=30n;h+=2n){
  const D=9n**h-8n**h;
  for(let m=1n;m<=201n;m+=2n){
   if(gcd(m,19n*D)/gcd(m,D)!==(mod(m,19n*gcd(m,D))===0n?19n:1n))throw Error('square seam');
   squarechecks++;
  }
 }
 console.log({s:String(s),M:String(M),N:String(N),layers:masks.size});
}
console.log({achecks,cellchecks,squarechecks,at20:[delta(5n,20n),delta(7n,20n),delta(35n,20n)].map(String)});

```
