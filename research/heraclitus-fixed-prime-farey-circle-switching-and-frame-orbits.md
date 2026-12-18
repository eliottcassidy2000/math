# Fixed-prime circle tournaments: switching and geometric frame counts

The [fixed-circle determinant construction](https://github.com/eliottcassidy2000/math/blob/541e7485e971c96284bb5b7773638cd9f5ea5ef4/research/chord-fixed-circle-determinant-universality-and-fixed-prime-cap.md) programs every labelled tournament by letting the prime vary. Now freeze q≡3 (mod 4) and a nonzero radius in F_q. The norm circle has 2m=q+1 points. A maximal nondegenerate frame chooses exactly one point in each of its m antipodal pairs. These frames have two distinct classification steps.

## At fixed projective labels: one switching class, no more

Replacing one representative by its antipode negates its determinant with every other representative, so it reverses exactly the incident arrows. Replacing a set realizes precisely cut switching. Thus on the fixed ordered antipodal labels there are exactly 2^(m−1) tournaments in this model, all in one switching class. No choice of lifts changes the product of the three directed signs around a named triangle. Conversely those triangle products determine a switching class: take the ratio of the two sign tables, use one root vertex to choose the switching signs, and the ratios on triangles through that vertex force all remaining edge ratios. This is the residue-field version of the archive's [geometric antipodal switching comparison](https://github.com/eliottcassidy2000/math/blob/282841c7aaafb50846d7a3b2c0f5660209f6be84/05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/STRESS_SPECTRUM.md). The fixed-prime condition removes the free-prime universality even when using every available projective direction.

## Exact geometric frame orbits

The circle is a coset of the cyclic norm-one group. Index its points by Z/(2m), with antipodal translation m. Rotations preserve orientation, and reflections reverse *all* determinant signs (their determinant is −1, a nonsquare). Let A be the number of rotation orbits of transversals, and B the number after also allowing reflections. Then
```
A = (1/(2m)) Σ_(d odd, d|m) φ(d) · 2^(m/d),
B = (A + 2^(m/2−1))/2.
```
These are geometric frame counts, not tournament isomorphism counts; an isomorphism of the output tournament need not come from an isometry.

For the rotation formula, a subgroup of even order contains the antipodal flip and fixes no transversal. A subgroup of odd order d has m/d orbits on antipodal pairs. A choice anywhere in one orbit propagates consistently around it, giving two free choices per orbit. Burnside gives A.

Write a reflection as j↦s−j. Since m is even, an even s swaps the points of one fixed antipodal pair, so it fixes no transversal. An odd s pairs up the m antipodal labels without fixing one; one choice per exchanged pair propagates under the reflection, giving 2^(m/2) fixed transversals. There are m reflections of each type. This proves B and shows that **exactly 2^(m/2−1) rotation classes have a geometric reflection carrying the frame to itself up to rotation**. The fraction of such classes is at most m·2^(−m/2).

| q | antipodal labels m | rotation frames A | rotation/reflection frames B | geometric self-converse frames up to rotation |
|---:|---:|---:|---:|---:|
| 11 | 6 | 6 | 5 | 4 |
| 31 | 16 | 2048 | 1088 | 128 |
| 43 | 22 | 95326 | 48175 | 1024 |

These are exactly the three primes in the earlier radius-65 example, but here each prime is held fixed and all its projective directions are used. The table says how much orientation freedom survives before any Hamilton-path count. It does not constrain the unrestricted Chan–Pak conjecture or select a Collatz crossing.

## Exact small census

```js
const m=6,N=2*m;
let T=Array.from({length:1<<m},(_,mask)=>Array.from({length:m},(_,j)=>j+(mask>>j&1)*m));
const enc=x=>x.reduce((q,j)=>q|1<<j,0);
let rot=new Set(),dih=new Set(),self=new Set();
for(let x of T){
 let a=[],b=[];
 for(let s=0;s<N;s++){
  a.push(enc(x.map(j=>(s+j)%N)));
  b.push(enc(x.map(j=>(s-j+N)%N)));
 }
 let p=Math.min(...a),q=Math.min(...b);rot.add(p);dih.add(Math.min(p,q));
 if(p===q)self.add(p);
}
if([rot.size,dih.size,self.size].join()!=="6,5,4")throw Error("frame census");
```
