# Erdős #141: which interior offsets are invisible to the entire prime wheel?

**Status: exact local criterion and finite thresholds, not a consecutive-prime result.**
[The eleven-term problem](https://conjectures.io/problems/erdos141-erdos-141-variants-eleven?mode=counterexample) asks for eleven equally spaced consecutive primes. The [ten-prime search record](https://doi.org/10.1090/S0025-5718-01-01374-6) already uses a wheel to force composites between the marks. Here we ask the reverse question: for which differences does a given wheel have an interior offset it *cannot* remove in any admissible residue class?

## Exact cost of a fraction

Put \(R=2310\) and \(d=Rs\). This is the ordinary required divisibility for eleven marks \(n+jd\), \(0\le j\le10\), when \(n>11\). Take the bank to include every prime at most \(B\) and all prime divisors of \(d\), and take \(n\) larger than all these primes. Call a non-mark offset \(0<h<10d\) **protected** if for every \(n\) for which no mark is divisible by any bank prime, no bank prime divides \(n+h\).

At a bank prime \(p\), the forbidden classes for \(n\) are exactly \(-jd\bmod p\). They never fill the field: for \(p\mid d\) there is one, and otherwise \(p\ge13\). All allowed local decisions can be combined by CRT. Consequently protection is equivalent to \(h\bmod p\) belonging to \(d\{0,\ldots,10\}\bmod p\) at every bank prime. In particular, \(\operatorname{rad}(d)\mid h\).

Write \(h/d=u/v\) in lowest terms, with \(0<u<10v,\ v>1\), and set \(P(u,v)=\prod_{j=0}^{10}(u-jv)\ne0\). Let \(\operatorname{rad}_{>11}(v)\) denote the product of distinct prime divisors of \(v\) exceeding 11. The **least multiplier \(s=d/R\)** for which this prescribed fractional offset is protected is exactly
\[
s_B(u,v)=v\,\operatorname{rad}_{>11}(v)
\prod_{\substack{13\le p\le B,\ p\ {\rm prime}\\p\nmid v,\ p\nmid P(u,v)}}p .
\]

Indeed, \(v\mid d\), and for every \(p\mid v\), the requirement \(p\mid h=du/v\) adds one to the exponent required in \(d\). The initial factor \(R\) supplies that extra exponent for \(p\le11\); for \(p>11\) one must pay for it in \(s\). This implies \(v\mid s\). If \(p\nmid v\) and already divides \(d\), it automatically divides \(h\). Otherwise \(h\equiv jd\pmod p\) iff \(p\mid u-jv\). Each failed prime therefore must be purchased as a distinct extra prime factor of \(s\). Conversely the displayed product supplies all those factors; any other prime introduced into \(d\) divides \(h\), so imposes no further condition. Reflection \(u/v\mapsto10-u/v\) preserves the cost.

The two kinds of payment are different: a denominator prime needs an extra exponent even above \(B\), whereas an outsider that misses all eleven marks requires a new first power only if it is in the wheel. Thus merely finding a small numerator with a smooth product of eleven differences does not certify protection.

For scale, put \(Q=\prod_{13\le p\le B}p\) over primes. Every such \(p\) divides \(P\) or the paid factor \(s/v\), so \(Q\le (s/v)|P|\). If \(u/v=a+x,\ a\in\{0,\ldots,9\},\ 0<x<1\), then \(|P|/v^{11}\le x(1-x)(a+1)!(10-a)!\le10!/4\). Hence
\[
s\ge(4Q/10!)^{1/11}.
\]
There is always a witness with \(s\le2Q\): take \(v\) the least power of two strictly greater than \(Q\), and \(u=v-Q\). Then \(\gcd(u,v)=1\), and each tested prime divides \(u-v\). Thus the minimum grows at least as a power of the wheel's prime product, but exists at every finite cutoff.

## Exact finite thresholds

Here \(t=h/R\). Lexicographically first reflected witness \((s,t)\) at each cutoff:

| Largest wheel prime | Minimum \(s\) | One \(t\) |
|---:|---:|---:|
| 13, 17, 19 | 2 | 1 |
| 23 | 4 | 17 |
| 29 | 6 | 19 |
| 31 | 6 | 29 |
| 37 | 33 | 161 |
| 41 | 35 | 93 |
| 43 | 45 | 16 |
| 47 | 55 | 17 |
| 53 | 96 | 235 |
| 59 | 625 | 9 |
| 61 | 3072 | 7037 |
| 67 | \(>15000\) | not determined |

In particular, through 61 the first such difference is \(7{,}096{,}320\), and through 67 there is none up to \(34{,}650{,}000\). A wheel not having a protected offset does **not** mean one assignment removes every outsider; it means each outsider can be removed separately. A protected offset may still be composite by a prime outside the bank. Neither direction proves or rules out a run of consecutive primes.

### Reproducible exact check

The first scan uses unreduced \((s,t)\) and residue rows, with \(\operatorname{rad}_{>11}(s)\mid t\). The second scans reduced fractions and uses the payment formula. The first tests 16,048,160 reflected admissible pairs; both recover the same minima through 61. Reflection is safe because its fixed point \(t=5s\) is a mark.

```js
(() => {
const Q=[13,17,19,23,29,31,37,41,43,47,53,59,61,67];
const assert=b=>{if(!b)throw Error("certificate mismatch");};
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
const outsideRad=n=>{let r=1;for(let d=2;d*d<=n;d++)if(n%d===0){if(d>11)r*=d;while(n%d===0)n/=d;}return n>11?r*n:r;};
const table=Q.map(p=>Array.from({length:p},(_,s)=>{
 const b=new Uint8Array(p);for(let j=0;j<=10;j++)b[j*s%p]=1;return b;
}));
const wheel=Q.map(()=>null), rational=Q.slice(0,-1).map(()=>null);
let checked=0;
for(let s=2;s<=15000;s++){
 const r=outsideRad(s), rows=Q.map((p,i)=>table[i][s%p]);
 for(let t=r;t<5*s;t+=r){
  if(t%s===0)continue;
  checked++;
  let i=0;
  while(i<Q.length&&rows[i][t%Q[i]]){
   if(wheel[i]===null)wheel[i]=[s,t];
   i++;
  }
 }
}
for(let v=2;v<=3072;v++){
 const base=v*outsideRad(v);
 if(base>3072)continue;
 const rows=Q.map((p,i)=>table[i][v%p]);
 for(let u=1;u<5*v;u++){
  if(gcd(u,v)!==1)continue;
  let s=base;
  for(let i=0;i<rational.length;i++){
   const p=Q[i];if(v%p!==0&&!rows[i][u%p])s*=p;
   if(s>3072)break;
   const t=s*u/v;
   if(!rational[i]||s<rational[i][0]||s===rational[i][0]&&t<rational[i][1])rational[i]=[s,t];
  }
 }
}
const expected=[[2,1],[2,1],[2,1],[4,17],[6,19],[6,29],[33,161],[35,93],[45,16],[55,17],[96,235],[625,9],[3072,7037]];
assert(checked===16048160);
assert(JSON.stringify(wheel)===JSON.stringify([...expected,null]));
assert(JSON.stringify(rational)===JSON.stringify(expected));
return {checked,wheel,rational};
})()
```

## Archive bridges

- [Fermat prime-cover survivor floors](https://github.com/eliottcassidy2000/math/commit/a19dc96513fe86c050df4a34502006868e56e35e) suggested measuring the part a sieve cannot see, here strengthening to a single offset surviving every admissible target class.
- [Tournament determinant prime-cover budgets](https://github.com/eliottcassidy2000/math/commit/d86b7ac138f31d43c35c5f27433a4c96041a9881) suggested marking the individual local failure and charging exactly the primes that repair it. Here each failure has one forced prime payment, not a general set-cover choice.
- [Mixed-radix carry intersections](https://github.com/eliottcassidy2000/math/commit/9d7c477bdf5478c6ca4cc2ba47e353103906753d) suggested testing the exponent lost at each denominator prime separately from support at primes away from the denominator.

Next: for gaps that are not protected, optimize the single CRT assignment jointly rather than inferring global coverage from pointwise removability. In particular a useful search objective is the minimum number of uncovered offsets at the smallest \(s\), keeping the prime-product cost in the state.
