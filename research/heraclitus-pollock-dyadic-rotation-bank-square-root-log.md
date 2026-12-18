# A dyadic angular bank gives square-root-log Pollock intervals

The [rational-circle ladder](https://github.com/eliottcassidy2000/math/blob/5d6c16f2733d89a4bb604b97a14d3652a4e61bfc/research/pollock-rational-circle-four-slot-banks-sublogarithmic-coverage.md) and the [three-index Eisenstein chart](https://github.com/eliottcassidy2000/math/blob/66084d4f71fcc883ad01a0ead6b2772b02ec3017/research/littlewood-pollock-growing-angular-three-slot-ladder.md) sample one angle at linearly many depths. Instead take subset products of rotations at geometrically decreasing angles.

**For every M≥3, some interval of M consecutive integers is represented by sums of O(√log M) distinct positive tetrahedral numbers at total index O(M^(1/3)). The first and second index moments are fixed across the interval.** The interval is constructed, and the number of summands still grows. This is a distinct-summand result, not the [15-slot construction with repetition](https://github.com/eliottcassidy2000/math/blob/a4c3fd9c152112257ed02be3d865a452be3e9e1c/research/pollock-fifteen-slot-fixed-moment-cubic-interval.md) and not five-term Pollock.

## Equally useful angular gaps without equally spaced points

In the norm-one circle of Q(√−3), use a fixed starting rotation of angle θ₀=2 arctan(√3/6) and optional rotations θ_j=2 arctan(√3/2^j), for j=6,…,n+5. The positive angles have θ_j≤2θ_(j+1), by concavity of arctan. With ε=θ_(n+5), backward induction gives θ_j≤ε+∑_(i>j)θ_i. Therefore the sorted set of all subset sums of the θ_j has maximum gap ≤ε. To see it, add to each point an interval of length ε. The smallest optional angle gives two touching intervals; thereafter the translate by the next angle always intersects the previous filled interval. This is the exact overlap argument on angles, before any arithmetic cube scaling. Duplicate subset sums do not matter.

Clear denominators with the common radius D=39∏_(j=6)^(n+5)(4^j+3), so log₂ D≤6+n(n+12). The initial point has integer pair (33,12) at radius 39, and the j-th rotation has numerator pair (4^j−3, 2^(j+1)) at denominator 4^j+3. Multiplication is (a,b)(c,d)=(ac−3bd,ad+bc) and preserves norm multiplicatively. Write a resulting point as u+i√3v at radius D, put B=4D, and use the three indices

    B+2u, B−u+3v, B−u−3v.

Their moments are 3B and 3B²+6D². Their tetrahedral total is a constant plus u(u²−9v²)=D³cos(3θ). The angle stays between θ₀ and θ₀+√3/16, a compact subinterval on which π/3<3θ<2π/3. An equality of any two indices would force the signed cubic readout to have absolute value D³, impossible on this subarc. Their bounds are 2D to 6D by the norm. The magnitude of the readout derivative after dividing by D³ is between 2 and 3, and θ₆>1/20. Consequently the bank has width D³/10≤W≤D³ and maximum gap g≤3D³θ_(n+5)≤2^(-n)D³. The effective radix is at least 1+2^n/10, while the log-height is only quadratic in n.

## Adaptive arithmetic ladder

At each current length L take n=⌊√(log₂ L/3)⌋−6 after a fixed sufficiently large distinct startup. This makes W≤L since log₂(D³)≤3(n+6)². Scale the three indices by q=⌊(L/g)^(1/3)⌋; all consecutive interval translates overlap or touch, and the new length L+Wq³ is at least L(1+2^n/80). The latter follows from floor(x)≥x/2 for x≥1. A full step thus increases log₂ L by Ω(√log L), equivalently increases √log₂ L by a fixed positive amount until the target. There are O(√log M) steps.

In the last step choose the smallest allowed scale reaching M. If the scale is one, the final width is <2M because W≤L<M. Otherwise its cube is at most eight times that of the preceding scale; minimality gives final width O(M). Scaling and translating preserve fixed moments across options and multiply every difference by the cube of the scale. Translate each new block beyond the preceding maximum index to retain global distinctness. The new block's untranslated height is O(Dq)=O((Wq³)^(1/3)) with an absolute constant. Nonfinal lengths at least double after the fixed startup, and all are ≤M. Summing the cost of the heights and their accumulated translations is O(M^(1/3)): the geometric decay is still summable with the extra factor counting subsequent blocks. This gives the asserted height with absolute constants. The lower exponent 1/3 is necessary for any interval of M positive totals at fixed total index.

As in the [octahedral and cube transfer](https://github.com/eliottcassidy2000/math/blob/b87ab47cd7d60f2bf981c47ff8a560e7fa8b2df9/research/hardy-pollock-sparse-radix-628-and-octahedral-transfer.md), the same bank gives steps 4 and 6; one bounded residue-selecting summand for each target's phase fills those progressions into consecutive intervals after discarding endpoint cells. Preserve distinctness by shifting all original indices above the selectors. The tetrahedral fixed-moment property is not asserted across the different selector classes.

## Exact replay for 8,190 marked triples

```js

const F=x=>(x**3n-x)/6n;
let checks=0;
for(let n=1;n<=12;n++){
 let D=39n,ring=[[33n,12n]];
 for(let j=6;j<n+6;j++){
  const q=1n<<BigInt(j),den=q*q+3n,cc=q*q-3n,ss=2n*q;
  ring=ring.flatMap(([a,b])=>[[a*den,b*den],[a*cc-3n*b*ss,a*ss+b*cc]]);
  D*=den;
 }
 const P=new Set();
 for(const [u,v] of ring){
  const B=4n*D,I=[B+2n*u,B-u+3n*v,B-u-3n*v];
  const z=u*(u*u-9n*v*v);
  if(u*u+3n*v*v!==D*D||I.some(x=>x<2n||x>6n*D)||new Set(I).size!==3||
   2n*(z<0n?-z:z)>D**3n||
   I.reduce((a,x)=>a+x,0n)!==3n*B||
   I.reduce((a,x)=>a+x*x,0n)!==3n*B*B+6n*D*D||
   I.reduce((a,x)=>a+F(x),0n)!==(B**3n-B)/2n+3n*B*D*D+z)
    throw Error("fixed moments");
  P.add(z);checks++;
 }
 const T=[...P].sort((x,y)=>x<y?-1:x>y?1:0);
 const W=T.at(-1)-T[0];let g=0n;
 for(let i=1;i<T.length;i++)if(T[i]-T[i-1]>g)g=T[i]-T[i-1];
 if(10n*W<D**3n||W>D**3n||(g<<BigInt(n))>D**3n)throw Error("gap bounds");
}
if(checks!==8190)throw Error("census");

console.log(checks);
```
