# Use the full return correction to extend Collatz phase charts

In a positive primitive cycle with k odd sites and h halvings, the *total* numerator of the phase error over one lap equals Δ=h ln 2−k ln 3. Every segment of at most k steps spends at most Δ, and every proper segment spends strictly less. Thus the moving chart does not need to budget the worst permitted +1 on every step.

For all [447 listed Banthia periods](https://github.com/anotb/collatz-density/blob/main/cycles/lengths.csv), conditional on the stated trajectory inputs, the [marked-band mechanical compiler](https://github.com/eliottcassidy2000/math/blob/901c38558d49132d1f6a55f6e5bc182192475498/research/collatz-marked-bands-six-billion-step-farey-horizon.md) remains necessary on any block of up to **116,470,297,728,270 odd steps**. For the shortest candidate it applies to any block of up to **4,300,088,629,776,830 odd steps**, one odd step short of a full lap. Compare the 6,586,818,669-step fixed-height guarantee. This does not assert the existence of any integer orbit through those bands.

## Neighbor window on the defect rather than on slope

Given an upper and lower Farey neighbor a/b>β=log₂3>c/d with determinant ad−bc=1, suppose a ln2−b ln3 exceeds the cycle's entire Δ. If an upper fraction P/Q>β has Q<b+d, it cannot lie strictly between the neighbors by the standard mediant denominator bound. It is therefore at or above a/b. More is needed than slope comparison: expand its integer exponent pair as (P,Q)=u(a,b)+v(c,d), with integers u≥1 and v≤0 (from determinants and Q>0). Its unnormalized defect is at least the defect of a/b, since the other defect is negative. Thus any q<b+d has ceil(qβ)−qβ>Δ/ln2. This is exactly the threshold ordering bound in the six-billion-step compiler: a difference of two threshold shifts comes from a contiguous subsegment, so is bounded by the entire cycle budget rather than by length times a uniform worst-case error.

For the common bound, the parents are 101470897268921/64021008208555 (upper) and 83130157078217/52449289519716 (lower). The upper parent charges more than 7.5×10^−15 in natural logs; the full sum on every row costs less than this. For the shortest row take the Farey parents of the row itself: the upper parent is its pair minus the lower pair (766512153894657,483615324366283). The upper parent's defect exceeds the row's full charge. At a full lap the nominal last threshold reaches 1 exactly when the total correction is added; it should be recorded as an equality with that same named cut, not as a second independent choice of phase.

## Relation to overlap and older archive work

Cover any shorter union of two overlapping windows by one mechanically marked chart, then restrict to the two original windows. This is a necessary common-phase test, not a claim that matching arbitrary ideal choices on the overlap yields an integer orbit. The same construction applies at the exact length b+d only after explicitly treating ties or reducing its own budget. Read this alongside the September [mod-six counterexample portrait](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_mod6_20260922_counterexample_portrait_audit.out) and [Ferrers weighted carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-weighted-ferrers-carry-descent-certificate.md): this time it is the *full return's* shared charge that protects both windows, not rerandomized bounds at each seam.

## Exact replay (source CSV as csv)

```js
const B=10n**80n;
function logs(d) {
  let lo=0n;
  for(let j=0n;j<160n;j++) lo+=2n*B/((2n*j+1n)*d**(2n*j+1n));
  const den=321n*d**319n*(d*d-1n);
  return [lo,lo+160n+(2n*B+den-1n)/den];
}
const [l2,u2]=logs(3n),[l3,u3]=logs(2n);
let D=0n,count=0;
for(const row of csv.trim().split(/\r?\n/).slice(1)){
  const [N,k,h]=row.split(",").map(BigInt), U=h*u2-k*l3;
  if(U>D)D=U;
  count++;
}
if(count!==447||D*10n**16n>=75n*B)throw Error("return budget");
function certify(a,b,c,d,num,den,L){
  if(a*d-b*c!==1n||b+d!==L+1n)throw Error("Farey pair");
  if(c*u2>=d*l3||(a*l2-b*u3)*den<=num*B)throw Error("defects");
}
certify(101470897268921n,64021008208555n,83130157078217n,52449289519716n,
        75n,10n**16n,116470297728270n);
const H=6815479227973696n,K=4300088629776831n;
// Defect of the upper parent exceeds defect of H/K by minus the lower parent's defect.
certify(6048967074079039n,3816473305410548n,766512153894657n,483615324366283n,
        H*u2-K*l3,B,4300088629776830n);

```
