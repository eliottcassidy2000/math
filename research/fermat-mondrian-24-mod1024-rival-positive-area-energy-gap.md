# Positive-energy gap for the mod-1024 Mondrian rival

The [tenth-bit census and exact positivity argument](https://github.com/eliottcassidy2000/math/blob/0dabc027391af371ba01495eeee50b0b845f9cd2/research/mondrian-24-tenth-bit-coupling-and-positive-uniqueness.md) leave a modular rival on the fixed 24-tile contact diagram. The rival odd widths are {8,9,11,13}. Here is a robust conclusion: **even allowing unequal areas, any positive integer realization in that rival class, with the same boundary and each area congruent to the target mod 1024, must have some normalized tile area off by at least 325,632**. This is a lower bound, not a claim of attainment or a statement about different contact diagrams.

## Quantitative orthogonality

Let the known equal-area solution have areas A and sides w*, h*. Let a candidate have sides w, h and the same graph incidences and boundary. Write r=w/w*, s=h/h*, δ=rs−1 coordinatewise. Then Σ(r−1)=0, because widths differ by a zero-boundary gradient in the width graph, and h* is a conserved flow. Likewise Σ(s−1)=0. Pair the width and height differences to get Σ(r−1)(s−1)=0. These facts use the linear conservation identities on the named contact graphs; see the cited census.

From s−1=(δ−(r−1))/r and Cauchy–Schwarz, putting B=Σ(r−1)²/r and ε=max|δ|:
```text
B = Σ (r−1) δ/r ≤ sqrt(B · Σ δ²/r)
B ≤ ε² Σ 1/r = ε²(n+B)
ε ≥ sqrt(B/(n+B)).
```
The same inequality holds with s in place of r. This is an explicit conditioning bound; no inverse-function neighborhood or real interpolation of a 2-adic residue is required. At zero area error it recovers the elementary uniqueness argument. For context, general uniqueness of order-equivalent prescribed-area rectangular cartograms is classical; see [Eppstein, Mumford, Speckmann and Verbeek, Lemma 3](https://arxiv.org/abs/0901.3924). The new calculation is the quantitative gap within this named modular rival.

## Evaluate the height loss

A=4,435,200 on the primitive 16,128 × 6,600 canvas. The rival's uniquely surviving width valuation profile at modulus 1024 is
`8,8,8,7,7,1,1,0,0,1,0,1,0,3,7,6,4,3,7,8,6,4,8,8`. I independently reproduced the valuation census: 441 rival / 157 published profiles at modulus 512; one each at 1024; rank 190 of 270 for both tenth-bit systems.

If a is a published half-height and the rival valuation for that height is k=8−v₂(w), minimize (b−a)²/(ab) over positive b≡2ᵏ (mod 2ᵏ⁺¹). The function decreases to a and increases thereafter, so only its two neighboring candidates, or the smallest positive one when a<2ᵏ, matter. The sum is about 0.129599. For example tile 9 has published half-height 576 but must have valuation 8, so its closest minimizer is 768 and costs 1/12 by itself. Summing all coordinates gives a guaranteed worst area error above 324,608 = 317·1024. Every error is a multiple of 1024, so the bound is 318·1024 = 325,632 (about 7.34% of A).

Exact arithmetic check of the last inequality:
```js
const A=4435200n, N=24n;
const height=[5775,3465,315,3150,350,2800,400,2400,576,2880,768,2304,1056,2816,2310,660,2640,1280,1650,2475,1980,880,825,495].map(BigInt);
const k=[0,0,0,1,1,7,7,8,8,7,8,7,8,5,1,2,4,5,1,0,2,4,0,0];
let P=0n,Q=1n;
for(let i=0;i<24;i++){
  const a=height[i], u=1n<<BigInt(k[i]), t=a>=u?(a-u)/(2n*u):0n;
  const b=u*(2n*t+1n), c=b+2n*u;
  const loss=x=>[(x-a)**2n,a*x];
  let [p,q]=loss(b); const [r,s]=loss(c);
  if(r*q<p*s){p=r;q=s;}
  [P,Q]=[P*q+p*Q,Q*q];
}
const cutoff=317n*1024n;
if(!(A*A*P>cutoff**2n*(N*Q+P)))throw Error("floor changed");
```

The [related ranking obstruction](https://github.com/eliottcassidy2000/math/blob/843bb29655b8d88cccd379268e6c7cc406b4f3e4/research/fermat-midpoint-nine-label-minimal-gluing-obstruction.md) is a different kind of real compatibility failure: three comparisons are enough to expose all failures through eight labels, but there is a nine-label sweep whose every proper deletion has a real solution while five comparisons cancel. The area identity uses signed quadratic energy instead of a linear cycle certificate.