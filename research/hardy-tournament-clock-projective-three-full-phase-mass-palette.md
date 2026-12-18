# Order-three full phase coverage has a sharp mass-palette bound

In the [open-band inverse-angle register](https://github.com/eliottcassidy2000/math/blob/22b21c7d03a19fc7066470b201ddf37438e92f9b/research/tournament-clock-exact-open-band-phase-capacity-all-periods.md), fix projective order q=3, full visibility of all material phases, positive masses of least period p≥3, and a positive pole parameter. The largest number of **distinct masses** is
```
p=3: 2;    p odd ≥5: 3;
p=4: 3;    p=6: 4;    p even ≥8: 5.
```
All bounds are attained with rational positive masses and λ=1. Thus order three can expose every phase, but repetition of masses is mandatory at every material period. The result does not exclude distinct masses at higher algebraic projective orders.

## Two angle letters and one shore parameter

Full coverage forces each angle to be π/3 or 2π/3, and their sum in units of π/3 must be nonzero modulo three. Both have the same sine. The radius equations give constant radii for odd p and alternating radii for even p. The coefficient c_j=2−λm_j is zero at a change of angle letter. At a same-letter pair it is +1 or −1 for odd p; for even p it is ±a on one parity and ±a^(-1) on the other, with a>0 free. Taking a=3/2 makes all five numerical values distinct and less than two. Least period p≥3 excludes an all-same angle word: it would produce a coefficient word of period at most two.

At p=3, a nonconstant cyclic two-letter word has only one same-letter site, so there are just two masses; the pattern with runs 1 and 2 has order three. At p=4, both letters cannot each occur at least three times, and even two same-letter sites of opposite sign would require the excluded run split 2+2 (total angle divisible by three). Runs 3+1 attain three masses. At p=6, getting both signs on both parities needs at least three letters of each sign. Those counts give total angle nine and lose order three, while runs 2+4 attain four different masses.

For odd p≥5 choose two contiguous runs each of length at least two, avoiding the single forbidden class for the first length modulo three. For p=5 the possible first lengths 2 and 3 already suffice; the larger sets of choices do as well. Both ±1 then occur. For even p≥8 choose two runs each of length at least three, again avoiding the single forbidden congruence. Each run has internal positions on both parities and hence all five masses occur. Each two-run angle word has least period p, which forces the material word to have least period p by the Floquet argument below.

## Exact count of labeled angle schedules

Let B_p count two-letter increment words that have least **angle** period p and total increment not divisible by three. Then
```
B_p = Σ_(d divides p, 3 does not divide d) μ(d) · (2/3)(2^(p/d)−(−1)^(p/d)).
```
Indeed the unrestricted count at length j is (2/3)(2^j−(−1)^j) by the three-root filter: the two nontrivial character sums of the letters 1 and 2 are both −1. A repeated word of multiplicity d passes the trace test only when 3 does not divide d and its base word passes. Invert this divisor relation. The words are labeled, not quotiented by rotation or reflection.

The number of labeled angle words that can occur at **least material period** p is B_p, plus B_(p/2) when p≡2 mod 4. To justify the distinction, a smaller material period translates the Floquet solution into the same (nonreal) eigenline for the full-period return. Since its Wronskian is unchanged, the scalar has modulus one. The angle increments and the radii must both repeat at that smaller period. Conversely any common period of radii and angles is a period of the coefficients by the inverse formula. Thus the material period is the least common multiple of the angle period and the radius period, which is one for equal radii and two for unequal shore radii. The extra admissible schedules are exactly the twice-repeated odd angle periods; a rational a≠1 realizes the extra alternation without violating positivity.

## Replay

Exhausts all two-letter schedules through length 18. The q=3 coefficient magnitudes can be tracked symbolically by sign and parity, without approximating Floquet phases.
```js
const count=[0],out=[];
for(let p=1;p<=18;p++){
 const mask=(1<<p)-1;let prim=0,possible=0,max=0;
 for(let x=0;x<=mask;x++){
  let ones=0;for(let z=x;z;z&=z-1)ones++;
  if((p+ones)%3===0)continue;
  let d=p;for(let j=1;j<p;j++)if(p%j===0&&(((x<<j)|(x>>>(p-j)))&mask)===x){d=j;break;}
  if(d===p)prim++;
  if(d!==p&&!(p%4===2&&d===p/2))continue;
  possible++;
  const b=new Set();
  for(let j=0;j<p;j++){
   const u=x>>j&1,v=x>>((j+p-1)%p)&1;
   b.add(u!==v?0:(u?-1:1)*((p&1)?1:1+(j&1)));
  }
  max=Math.max(max,b.size);
 }
 let N=(2*(2**p-(-1)**p))/3;
 for(let d=1;d<p;d++)if(p%d===0&&(p/d)%3!==0)N-=count[d];
 if(prim!==N)throw Error([p,prim,N]);count.push(prim);
 if(p>=3){
  const want=p===3?2:p===4||p%2?3:p===6?4:5;
  if(max!==want||possible!==prim+(p%4===2?count[p/2]:0))throw Error([p,max,possible]);
 }
 out.push([p,prim,possible,max]);
}
console.log(out);
```
