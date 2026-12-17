# Every integral 5/13 ray still excludes a single square rival through length 81

Continue the [all-ray through-80 exclusion](https://github.com/eliottcassidy2000/math/blob/ffb0c2d815f820c23e55370c34fd19114ec5960d/research/collatz-first-71-cylinders-all-integral-5-13-rays-single-square-excluded-through80.md). At length 81 each of the two fixed ternary cylinders has 97 legal candidates before the square screens, and 28 after the orbit-free screen. Applying the all-ray screen to those 56 new words gives 224 new word/orbit tests; all fail. This is again an all-word statement on the two named cylinders, at either landing and without requiring the deeper dyadic corridor; it does not exclude ordinary rivals.

The old four-prime bank {13,17,29,73} fails on exactly 28 of the 224 new word/orbit rows, all on landing 5. The sharp minimum through 997 is now **six primes**, and the sharp least last prime is **71**. Both optima are attained together by {7,13,29,41,43,71}. These are one-prime-per-word/orbit vetoes, as in the earlier note; shared-exponent constraints across different primes could certify a different bank.

## Exact replay

Use the source of the [length-56 search](https://github.com/eliottcassidy2000/math/blob/e160ab85af47ba9c22ca821231ffc0f573ce20fc/research/collatz-landing5-square-source-with-chord13-excluded-through56.md) defining `run`, before its enclosing return. Set `n0=1019n+512n*3n**14n*12n+8192n*3n**14n*V, G=8192n*3n**42n` for each of the two cylinder representatives V, as in the [through-80 word search](https://github.com/eliottcassidy2000/math/blob/221a23e89d48647e014239f14080577464347299/research/collatz-71-cylinders-first-square-rival-address-and-responsive-root.md). Use `analyze(V,run(A0[0][0],[5,13],81,81))` and retain rows with null final field, giving EXTRA; do not keep the old outer loop. Each `analyze` output has length 97 and each EXTRA row-list length 28.

In the all-ray audit use `OUT=tests(REPORT)` and additionally `NEW=tests(EXTRA)`. Keep the old function `opt` and replace the frontier assertion by:

```js
const B=OUT.concat(NEW).flatMap(r=>r.flatMap(x=>x[6].map(([j,p])=>p)));
const old=[13,17,29,73],win=[7,13,29,41,43,71];
if(B.length!==412||B.filter(a=>!a.some(p=>old.includes(p))).length!==28||
 B.some(a=>!a.some(p=>win.includes(p)))||Math.max(...B.map(a=>a[0]))!==71||
 opt(B,1,997,5)||!opt(B,1,71,6))throw Error("81 bank");
```
