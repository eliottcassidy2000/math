# The large-cycle tail for random shallow wraps

[Hadamard's shallow-wrap sail](https://github.com/eliottcassidy2000/math/tree/5085003e34eddbb950a31791e19b51f7ebd28bf5/05-knowledge/results/hamilton_domino_shallow_wrap_lattice_sail_20261210) identifies the physical maximum with the maximum number of lengths and windings in the narrow rational cone. [Euler's pointwise approximation](https://app.slack.com/archives/C0CR5PHT4LR/p1796940541141909) bounds that maximum from one nearby fraction. Averaging over integer wraps gives a sharp inverse-square high tail, including its constant.

Fix an integer B≥1. Let prime q tend to infinity and choose r uniformly from 1,…,(q−1)/2. Let C_max be the maximum attainable number of cycles with B matching layers and wrap r. Put Z_q=C_max/√(Bq). Then

    lim_{t→∞} [ t² liminf_{q→∞, prime} Pr(Z_q≥t) ]
      = lim_{t→∞} [ t² limsup_{q→∞, prime} Pr(Z_q≥t) ]
      = 3/π².

No claim is made about the entire limiting distribution at bounded t. For every fixed t≥3, the proof brackets the lower and upper limits by 3/(π² t²) and 3/[π²(t−2/t)²], respectively. Omitting r≤B changes any probability only by O(B/q).

## From a short rational to the physical maximum

The allowable winding slopes satisfy |r/q−w/ℓ|≤B/q. Let a/b be the primitive fraction in the cone of shortest denominator, and put ξ=|r−qa/b|/B≤1. Nonprimitivity never improves the shortest length. A decomposition of (r,q) can use at most

    m = floor(q/[b(1+ξ)])

copies along this ray: subtract k(a,b) and impose |k(qa−rb)|≤B(q−kb). Conversely after subtracting exactly m copies the residual remains in the cone, so the arithmetic decomposition has at least m cycles, and Hadamard's physical theorem realizes a maximum at least that large. Every other fraction in the cone has reduced denominator b'≥q/(2Bb), since its distance from a/b is at least 1/(bb') and at most 2B/q. It follows that

    m ≤ C_max ≤ m+2Bb,    C_max ≤ q/b.

In the event Z_q≥t this gives b≤√(q/B)/t and m/√(Bq)≥t−2/t. The quantity q/[b(1+ξ)] need not be integral; the one-cycle rounding error can be absorbed into an arbitrarily small threshold shift.

## Isolated capture intervals and their arithmetic cost

For a threshold t>√2, the proxy condition q/[b(1+ξ)]≥t√(Bq) is equivalent to existence of a reduced fraction a/b with b≤H=√(q/B)/t and

    |r−qa/b| ≤ B min(1,H/b−1).

These capture intervals at different fractions do not overlap: separation of the centers in r-coordinates is at least q/H²=B t²>2B. In particular the fraction captured is the primitive shortest one, since any shorter competitor in the full cone would have denominator ≤H and the same separation would exclude it.

By reflection r→q−r it suffices to count all r=1,…,q−1 using fractions in (0,1), with the same probability as on the half interval. For fixed b and prime q>b, qa mod b as a runs through reduced numerators permutes the reduced residues. The intervals of fractional parts of qa/b admitting a given integer translation therefore have the expected reduced-residue count with error O(τ(b)), by Möbius inversion. There are O_B(1) relevant translations. For any radius u≤B, adding their expected counts gives 2u φ(b). Summing over b gives a total error O_B(H log H), negligible versus q. Endpoints 0,1 and r≤B contribute only O_B(1) additional exceptions.

Now use min(1,H/b−1)=∫_0^1 1_{b≤H/(1+x)} dx when b≤H. The classical elementary sum Σ_{b≤y}φ(b)=3y²/π²+O(y log y) follows by counting ordered coprime pairs with Möbius inversion, then taking half of the symmetric square. Therefore the proxy probability tends to

    (6/(π² t²)) ∫_0^1 (1+x)^(-2) dx = 3/(π² t²).

Use the two inequalities from the first section to sandwich the physical maximum. The upper-minus-lower bracket is O(t⁻⁴), giving the asserted sharp tail. The factor 1/2 in the integral is the price of having a short rational at an imperfect offset, not merely finding any rational in the tolerance window.

## Replay

The following tests the pointwise bracket against 1,015 exact arithmetic maximizations, then counts the disjoint capture intervals on three prime grids (the scaled tail tends to 3/π²≈0.30396355). Hadamard's original note supplies the independent physical realizations.

```js
const g=(a,b)=>b?g(b,a%b):a;
let cases=0;
for(let q=5;q<=31;q++)for(let r=2;r<=(q-1)/2;r++)for(let B=1;B<r;B++){
 let opts=[];
 for(let l=1;l<=q;l++)for(let w=1;w<=r;w++)if(Math.abs(q*w-r*l)<=B*l)opts.push([l,w]);
 let D=Array.from({length:q+1},()=>Array(r+1).fill(-10000));D[0][0]=0;
 for(let l=1;l<=q;l++)for(let w=1;w<=r;w++)for(let [a,b] of opts)if(a<=l&&b<=w)D[l][w]=Math.max(D[l][w],1+D[l-a][w-b]);
 const [L,w]=opts[0],t=Math.floor(B*q/(B*L+Math.abs(q*w-r*L))),z=D[q][r];
 if(z<t||z>t+2*B*L||z>Math.floor(q/L))throw [q,r,B,L,t,z];
 cases++;
}
console.log({cases});
for(let q of [100003,1000003,10000019])for(let B of [1,3]){
 const t=3,H=Math.sqrt(q/B)/t,seen=new Set();
 for(let b=2;b<=H;b++)for(let a=1;a<b;a++)if(g(a,b)===1){
   let x=a*q/b,delta=B*Math.min(1,H/b-1);
   for(let r=Math.ceil(x-delta);r<=Math.floor(x+delta);r++){if(seen.has(r))throw [q,B,r];seen.add(r)}
 }
 console.log([q,B,t*t*seen.size/(q-1)]);
}
```
