# The first live square chord can have a square rival

Start from the [complete two-class parametrization](https://github.com/eliottcassidy2000/math/blob/3617f6ca8f4f77f2fa2e8dece94bf6f479e0af2e/research/collatz-first-even-cooling-square-live-one-hop-join.md). After the shortcut word 111100, the first square chord is n+y=z² with z≡±50 mod 145. The fresh odd predecessor is m=(2y−1)/3=(54z²−5)/145. The parity of z is decisive: even z forces m≡3 mod 8, as in [the independent even-root cooling analysis](https://github.com/eliottcassidy2000/math/blob/b416b4af30f3a07fcce50a0b5d74e808e5d55b1c/research/littlewood-collatz-first-live-cooling-square-and-pell-veto.md); odd z instead gives m≡1 mod 8 and a genuine square rival is possible with no extra inverses.

Put z=5t. Requiring m=w² is exactly 270t²−29w²=1. The odd predecessor w² forces odd w, and then the conic forces odd t modulo 8. Modulo 29 it gives 3t≡±1, i.e. t≡10 or 19. The only positive odd candidate below 39 is t=19, yielding m=3361, not a square. The next candidate t=39 gives w=119. Therefore the least seed with both square marks in this earliest live cooling model is
```
n=16783, y=21242, m=14161=119²,
n+y=38025=195², first drop y/2=10621 at shortcut 7.
```
This first square chord occurred at shortcut 6. A single odd step sends m to y, while the original incoming edge was even.

There are infinitely many: (u,v)=(821339,9282) satisfies u²−7830v²=1. Iterate (t,w) ↦ (u t+29 v w, 270 v t+u w) beginning at (39,119). Direct expansion preserves the marked conic and strict positivity. Any conic solution has the required z residues by the raw-square equation modulo 145. Both square marks therefore persist on one exact seed, and the drop address stays 7. This is **not** a square seed, since n≡15 mod 64, and is not a universal Collatz descent certificate.

## The Pell orbit is exhaustive

Set X=270t, D=7830 and α=X+w√D, so α times its conjugate is 270. With ε=821339+9282√D, multiplication by ε or its inverse preserves integer (t,w). Every positive solution has α>√270, and dividing by a unique power ε^k, k≥0, gives a reduced solution α₀ in [√270,ε√270); its w₀ is nonnegative. Since ε<1,642,678 and √270<17, its t₀=(α₀+270/α₀)/540 is less than 52,000. The only compatible positive pair in that entire range is (39,119), by the exact replay below. (w₀=0 does not solve the equation.) Thus **all** doubly marked seeds in this earliest live cooling model are on the one Pell orbit from (39,119). In particular the number with n≤X is log(X)/(2 log ε)+O(1).

```js
function sqr(n) {
  let a=0n,b=1n;
  while(b*b<=n)b*=2n;
  while(b-a>1n){let c=(a+b)/2n;if(c*c<=n)a=c;else b=c;}
  return a;
}
const hits=[];
for(let t=1n;t<52000n;t+=2n){
  if(t%29n!==10n && t%29n!==19n)continue;
  const q=(270n*t*t-1n)/29n, w=sqr(q);
  if(w*w===q)hits.push([Number(t),Number(w)]);
}
if(JSON.stringify(hits)!=="[[39,119]]")throw Error("reduced orbit census");
if(821339n**2n-7830n*9282n**2n!==1n)throw Error("unit");
```
