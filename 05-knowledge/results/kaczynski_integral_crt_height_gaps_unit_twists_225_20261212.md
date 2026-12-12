# Integral gluing height also sees the unit twist: 225 has four distinct crossed profiles

[Euler's radius-225 example](./euler_absolute_marked_perfect_cube_crt_alignment_height_225_20261212.md) separates a common valuation order from a crossed one. There is a further distinction: **even the same crossed valuation order can have different section heights**, because the comparison of the two residual units matters. A circular-gap rule gives the exact answer for every two-coordinate chart.

## Exact marked fiber cover

Take a surjective pair x,y -> a x + b y (mod M), meaning gcd(a,b,M)=1. Put s=gcd(b,M), t=gcd(a,M), Q=M/(st), assume Q>1, and write a=tA,b=sB. The s and t are coprime; A,B are units modulo Q. With x,y in [−H,H] put W=2H+1.

At the target, the residues modulo s and t fix x mod s and y mod t separately. Each of the st fibers can be written x=x0+s u, y=y0+t v, where u,v run over two consecutive intervals. After translating the section by a fiber-dependent offset and dividing by st, the target is Z/Q and the read is u+λ v with the **marked unit ratio λ=B/A mod Q**. This is one common coordinate ratio before taking residues, not one independent answer at each prime.

If the two interval sizes are U,V>0, let g_i be the successive circular gaps between the distinct residues λj, 0≤j<V. The number of targets reached is exactly
```
sum_i min(U,g_i).
```
Indeed each residue of the second interval starts a run of U consecutive targets; in the gap to the next starting point it covers the first min(U,g_i) sites. It follows that the radius test is
```
floor(W/s), floor(W/t) must both be positive,
max circular gap of {0,λ,...,(floor(W/t)−1)λ} ≤ floor(W/s).
```
Both minimal interval sizes occur, independently in the two residue lists, and increasing either length does not hurt. Summing the fiber counts with their actual lengths gives the full image-size function, not merely a diameter obstruction. If either interval is empty that fiber has zero reach.

## Best and worst unit twists can be arbitrarily far apart

For any V distinct starts on a circle of size Q, adding U consecutive sites reaches at least min(Q,U+V−1): sum min(U,g_i) is minimized when V−1 gaps are one and the remaining gap is maximal. This follows by transferring units from a smaller gap to a larger until all but one are one, a move that cannot increase the sum of capped lengths. The equal residual coefficients λ=1 (also −1) attain the lower bound. Thus the **worst** exact radius among all unit twists is the first W with floor(W/s)+floor(W/t)−1≥Q (and both floors positive).

For a fixed pair of distinct primes p,q and M=(pq)^r, r≥2, keep the full ordered valuation register gcd(a,M)=q, gcd(b,M)=p. Let Q=M/(pq). Every coverage requires floor(W/p) floor(W/q)≥Q, hence W≥sqrt(M). But a unit twist can give W=sqrt(M)+O_(p,q)(1): take λ≤floor(W/p) within pq of it and congruent to 1 mod pq; then the consecutive U-runs touch and cover at least V λ ordinary integers before reduction. For example W≥sqrt(M)+max(q,p(pq+1)) ensures λ≥sqrt(M)/p and V≥sqrt(M)/q. The resulting weight pair a=q,b=pλ has exactly the same marked valuations. Thus the best radius is sqrt(M)/2+O_(p,q)(1) while the worst is M/[2(p+q)]+O_(p,q)(1). Their ratio is unbounded, with the same ordered valuation data throughout.

## All four profiles for the crossed modulus 225

For a=5, b=3λ with λ a unit mod 15, the two forced residue counts at H=7 are exactly five and three. There are four sign classes of unit ratios. Their reached classes at H=7 and first full radius are
```
λ up to sign       1    2    4    7
reachable        105  135  195  165
first radius      15   12   10   10
```
For instance the unit-4 chart uses weights (5,12). It reaches 195 of 225 sites at height 7 and all slots at height 10, while the previously crossed (5,3) needs height 15. No crossed twist reaches the volume-perfect height 7. This example distinguishes three levels: local valuations, inter-prime order, and the surviving unit phase in a fixed crossed order.

```js
function check(H,l){
 const W=2*H+1,U=Math.floor(W/3),V=Math.floor(W/5);
 if(!U||!V)return false;
 const b=[...new Set(Array.from({length:V},(_,j)=>l*j%15))].sort((a,b)=>a-b);
 return Math.max(...b.map((x,i)=>(i+1<b.length?b[i+1]:b[0]+15)-x))<=U;
}
function reach(H,l){
 const S=new Set();for(let x=-H;x<=H;x++)for(let y=-H;y<=H;y++)
  S.add(((5*x+3*l*y)%225+225)%225);return S.size;
}
const L=[1,2,4,7],R=L.map(l=>Array.from({length:16},(_,i)=>i).find(h=>check(h,l)));
if(R.join()!=='15,12,10,10'||L.map(l=>reach(7,l)).join()!=='105,135,195,165')throw Error('225 charts');
```

The [unequal-radix precedence graph](./hadamard_mixed_radix_crt_poset_and_maximal_local_blindness_20261212.md) addresses the exact volume threshold; the gap profile here quantifies the height after an order fails. The [Eisenstein collision ratio census](./kaczynski_elliptic_packet_addition_43_collision_ratios_20261212.md) supplies the precedent for normalizing one marked unit without dropping the ratio, and [Gauss's marked local cylinder](https://github.com/eliottcassidy2000/math/commit/54f73f034e6c0d91a0055a3a3805be73ed09a52a) supplies the actual height question. All of these are finite integral section models, not an absolute shtuka construction.
