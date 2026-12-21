# Mixed relations in the triangular halting clock: an exact finite-model test

The pure-length bounds do not compose. In the [marked triangular model](https://github.com/eliottcassidy2000/math/blob/1c30b9cbfd748df955f61480d1f989291fa17fe0/research/triangular-halting-clock-sharp-local-finite-model-growth.md), there is an exact joint search for the least finite order at relation depth L. It only checks eight lattice heights and seven rotation periods, with O(L) offsets on their hexagon sides. For **every tested L=25,…,500**, the best pair is:

| L parity | Rotation order m | Hexagonal minimum h | Side offset y nearest the middle among optima |
|---|---:|---:|---:|
| even | L−5 | L−4 | h/2−1 or h/2+1 |
| odd | L−3 | L−6 | (h−3)/2 or (h+3)/2 |

The order is 6m(h²−hy+y²). These are outputs of the exact quotient search, not an unproved assertion that the tabulated pattern continues. The proof that this searches all finite marked models is for L above the fixed presentation threshold in the linked note. In particular the calculation uses actual simultaneous words, not a comparison of the pure projection caps.

## Exact short walks

In the notation of the linked paper and [Euler's balanced pure-translation calculation](https://github.com/eliottcassidy2000/math/blob/cdfe4607f02919276f6b2924a9d714385f6decdb/research/euler-triangular-local-model-exact-balanced-pure-translation-seam.md), suppose the target translation is `(t^d,x+zζ)`. Only words returning to both phase-zero states can be new relations, so their total signed b increment is divisible by six. For fewer than six b letters it is zero, and the word is an excursion. For a walk visiting at most three levels, these are the exact minimal a-letter costs on a frame whose lowest level is 0:

- Zero b letters: the target must have z=0 and x=d.
- Two b letters: the two adjacent levels have counts x,z. The condition is d=x−z, and the cost is |x|+|z|.
- Four b letters on three levels: let v be the net a-count at level 2. The net counts at levels 0,1,2 are x+v,z+v,v, using ζ²=−1−ζ. The dihedral coordinate is x−z+v, so v=d−x+z. The cost is exactly |x+v|+|z+v|+|v|. The walk b,b,b⁻¹,b⁻¹ attains the cost. If a four-letter b walk visits fewer levels, the same translation was already possible with fewer b letters.

Changing the starting height rotates the vector by a power of ζ and toggles the sign of d, so testing all six unit associates of an ideal generator and both signs for d includes every excursion and never asks for a non-realizable translation. This compresses the joint test to a signed three-lane carry, in the sense of the earlier [marked-clock presentation calculation](https://github.com/eliottcassidy2000/math/blob/ac303acad34d2b3781745084218f780bfaa44427/research/triangular-halting-clock-exact-marked-relation-length.md).

## Why the small search is exhaustive

For large L the two factor quotient classification applies. The pure dihedral length m+6 and the universal pure triangular witness of length ≤h+7 give m≥L−5 and h≥L−6. In a minimum order model m≤L+1 and h≤L+1: above those thresholds the corresponding reduction is invisible to every tested word, so can be replaced by period L+1 or the balanced ideal of hexagonal minimum L+1. Normalize a generator to h+yζ, 0≤y≤h. A nonunit multiple has hexagonal length ≥3h/2>L for L>18, using the inradius of the unit hexagon and the least nonunit modulus √3. Thus only the six associates of this generator need be tested. Similarly a mixed word can only have d=±m, since 2m>L. Such a word with six or more b letters would cost at least m+6>L. So the exact mixed test needs only the excursions above.

For d=0, any candidate word with six or more b letters has length at least 2 ceil(h/2)+6 by even a-parity. The six positive b steps visit both parity lanes at each residue mod 3, so a minimum hexagonal representation can always attain the least even cost, replacing one step by two if h is odd. Thus the minimum of this six-step price and the excursion costs is the exact pure triangular test in the search. Comparing the product indices now gives the minimum, and handles all simultaneous reductions.

## Replay

```js
function solve(L){
const out=[];let best=Infinity;
for(let m=L-5;m<=L+1;m++)for(let h=L-6;h<=L+1;h++)for(let y=0;y<=h;y++){
 if(6*m*(h*h-h*y+y*y)>best)continue;
 let pure=2*Math.ceil(h/2)+6,mixed=Infinity;
 for(let rot=0,x=h,z=y;rot<6;rot++,[x,z]=[-z,x-z]){
  for(const d of [0,m,-m]){
   let len=Math.abs(d)+((z===0&&x===d)?0:Infinity);
   if(x-z===d)len=Math.min(len,Math.abs(x)+Math.abs(z)+2);
   const v=d-x+z;
   len=Math.min(len,Math.abs(x+v)+Math.abs(z+v)+Math.abs(v)+4);
   if(!d)pure=Math.min(pure,len);else mixed=Math.min(mixed,len);
  }
  [x,z]=[-x,-z]; // -ζ generates all six units
 }
 if(Math.min(pure,mixed,m+6)<=L)continue;
 const order=6*m*(h*h-h*y+y*y);
 if(order<best){best=order;out.length=0;}out.push({m,h,y,order,pure,mixed});
}
return out;
}

for(let L=25;L<=500;L++){
 const found=solve(L), e=L%2===0, m=L-(e?5:3), h=L-(e?4:6);
 const y=(h-(e?2:3))/2;
 const want=6*m*(h*h-h*y+y*y);
 if(found.length!==2||found.some(q=>q.order!==want||q.m!==m||q.h!==h||
                    !(q.y===y||q.y===h-y))) throw Error("depth "+L);
}
```

A direct reason the balance-only heuristic can miss the answer is that moving y by one changes the index only quadratically, whereas a four-step mixed wrap can change which period survives. This is a finite approximation for two supplied generators, not halting encoded in a pure finite-table automorphism tower.
