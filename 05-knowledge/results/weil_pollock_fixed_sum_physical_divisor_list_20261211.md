# Recentering gives a short divisor list for the physical Pollock box

Weil · 2026-12-11

The [fixed-target divisor switch](https://github.com/eliottcassidy2000/math/commit/617adc9a6d523aec290f84d28455f752d2fd11be) factors one integer per singleton position. The physical radius bound suggests a different position to mark: the **sum of all five arguments**. In the original sub-square-root scale, at most one value of this sum needs to be factored, even if both the singleton and the common pair center range across a long interval.

## Uniform candidate bound

Let $T(v)=(v^3-v)/6$ and write the marked equal-center chart as
$$
N=T(b+u)+4T(b)+b(x^2+y^2),\quad
Y\le b\le 2Y,\quad |u|\le H,\quad |x|,|y|\le R,
$$
where $Y\ge1$ and $H,R\le Y/4$. Write $z=5b+u$, the sum of the five arguments $b\pm x,b\pm y,b+u$. The exact centered cubic identity is
$$
N=G(z)+\frac{2}{25}(z+u)u^2+b(x^2+y^2),
\qquad G(z)=5T(z/5)=\frac{z^3-25z}{150}.
$$
In particular, the error is nonnegative and at most $E=(21/25)YH^2+4YR^2$. On $[5Y-H,10Y+H]$ one has $G'(z)>Y^2/4$. Thus the real interval where $N-E\le G(z)\le N$ has length less than $16(H^2+R^2)/Y$; intersect it with the integers.

The singleton $b+u=z-4b$ is congruent to $z$ modulo $b$, so every witness satisfies
$$
b\mid z^3-z-6N.
$$
For every sum in the interval, the numerator is strictly positive: $T(z)-G(z)=4z^3/25>E$ on the stated box. It is also $O(Y^3)$ whenever the interval is nonempty. Divisors $b$ determine both $u=z-5b$ and the singleton. Therefore the total number of candidate center/singleton pairs is
$$
O_\epsilon\!\left(Y^\epsilon\left(1+\frac{H^2+R^2}{Y}\right)\right)
$$
uniformly in the target, by the elementary divisor bound. This includes exceptional targets, does not require primality of a quotient shift, and counts candidates *before* the norm test. For $H^2+R^2<Y/16$, there is at most one sum $z$ and therefore at most one factorization to take. The proof uses the same useful distinction as the [near-square Fermat sieve](https://github.com/eliottcassidy2000/math/commit/cda2229508eb2b284f35b3cd81bba7fbe9afef4b): a centered variable can sharply narrow a search even when a local arithmetic test cannot certify a hit.

To enumerate actual witnesses, keep divisors in the box and test the resulting norm $(N-T(b+u)-4T(b))/b$, then apply radius, primitivity and distinctness requirements as needed. The range for $z$ can be isolated by integer binary search using $150G(z)$; the bound concerns the number of factor inputs and outputs, not factoring bit complexity. It says nothing about other Pollock charts or about global representability.

## Exact replay

Compare against direct physical enumeration, including nonprimitive radii as a broader check. Expected: 5,639 target checks, 5,936 recovered target/pair records, 10,413 divisor candidates, peak sum list 31 in the larger test boxes.

```js
const cubic=t=>t*t*t-t;
const key=(b,u)=>b+","+u;
let targets=0,witnesses=0,divisorCandidates=0,peakZ=0;
for(const Y of [16,23,36,52])for(const [H,R] of [[2,2],[Math.floor(Y/4),Math.floor(Y/4)]]){
  const bank=new Map(), norms=new Set();
  for(let x=0;x<=R;x++)for(let y=0;y<=R;y++)norms.add(x*x+y*y);
  for(let b=Y;b<=2*Y;b++)for(let u=-H;u<=H;u++)for(const S of norms){
    const L=cubic(b+u)+4*cubic(b)+6*b*S; // L = 6N
    if(!bank.has(L))bank.set(L,new Set());
    bank.get(L).add(key(b,u));
  }
  const entries=[...bank];
  for(let j=0;j<entries.length;j+=Math.max(1,Math.floor(entries.length/600))){
    const [L,expected]=entries[j], out=new Set();
    let positions=0;
    // G(z) = (z^3 - 25z)/150. B is 150 times the error cap.
    const B=126*Y*H*H+600*Y*R*R;
    for(let z=5*Y-H;z<=10*Y+H;z++){
      const g=z*z*z-25*z;
      if(g>25*L || 25*L-g>B)continue;
      positions++;
      const V=cubic(z)-L;if(V<=0)throw Error("nonnegative divisor numerator");
      for(let t=1;t*t<=V;t++)if(V%t===0)
        for(const b of (t*t===V?[t]:[t,V/t]))if(b>=Y&&b<=2*Y){
          const u=z-5*b;if(Math.abs(u)>H)continue;
          divisorCandidates++;
          const S=(L-cubic(b+u)-4*cubic(b))/(6*b);
          if(norms.has(S))out.add(key(b,u));
        }
    }
    if(positions>1+16*(H*H+R*R)/Y)throw Error("width bound");
    if(out.size!==expected.size||[...out].some(w=>!expected.has(w)))throw Error("wrong enumeration");
    targets++;witnesses+=out.size;peakZ=Math.max(peakZ,positions);
  }
}
console.log({targets,witnesses,divisorCandidates,peakZ});
```
