# Sharp universal second-moment switching: 14 marks, 21 trimmed slots

The unique six-site second-moment switch found in the [cap-42 census](https://github.com/eliottcassidy2000/math/blob/f62f0aaca7678a3f4e47969adf6177bb673416f2/research/gilbreath-six-chunk-prouhet-switch-exact-moment-census.md) gives a smaller universal binary switching library. Pair
```
P=(1−z)(1−z²)(1−z³),   R=(1−z)(1−z⁵)(1−z⁷).
```
The first has six marked positions and the second eight. Both sets of coefficients are in {0,±1}; both preserve the colored moments through degree two. In every radix b≥2 their jump gcd is exactly (b−1)³.

If p divides P(b) but not b−1, the order of b mod p must be 2 or 3. Neither divides a step of R. For primes dividing b−1 use R for p=2 or 3, and P for all others: their respective steps are units, so each factor contributes exactly v_p(b−1). This proves the equality. Assigning consecutive colors on the ± supports gives these exact jumps up to sign.

## Why 14 marked positions are necessary

Each nonzero binary switch needs three sites on each side at minimum: the first two moments uniquely determine an unordered pair from its sum and product. With exactly three on each side, equality of square sums modulo 4 forces equality of the number of odd positions, since each such count is in [0,3]. Thus every six-mark switch has the factor z+1 and gives a spurious common factor at radix 2 if no larger switch is present. At least two switches are necessary: a single template would require its quotient by (z−1)³ to have absolute value one at every b≥2, forcing a constant ±1, whose cubic has forbidden coefficients ±3. So the total cost is at least 6+8, even allowing more than two templates.

## At 14 marks one extra slot is unavoidable

Trim each template by translating its least marked position to zero, and define its slot length as its largest marked position plus one. The displayed templates need 7+14=21 slots. The [old 8+8 pair](https://github.com/eliottcassidy2000/math/blob/7932345cc93667f1d1c772a47c2fea1b16cec912/research/prouhet-base-independent-two-switch-sharp-gcd.md) uses 8+12=20. To test total lengths at most 20, enumerate disjoint supports of size three and four with equal first and second moments. The eight-site switch must have different odd counts on its two supports, otherwise the factor z+1 remains. Only length pairs (7,10),(7,12),(9,10) remain (each unique up to sign in its respective lengths); their jumps have gcd 7 at radix 2. So a 14-mark library needs at least 21 slots if the two trials use separate slots. This does not optimize layouts sharing physical slots.

```js
function census(n,w){
 const M=new Map(), out=[];
 for(let s=1;s<(1<<n);s++){
  const A=[];for(let i=0;i<n;i++)if(s>>i&1)A.push(i);
  if(A.length!==w)continue;
  const k=[A.reduce((s,x)=>s+x,0),A.reduce((s,x)=>s+x*x,0)].join();
  const t=M.get(k)??[];
  for(const [u,B] of t)if(!(s&u)&&((s|u)&1)&&((s|u)>>(n-1)&1))out.push([A,B]);
  t.push([s,A]);M.set(k,t);
 }
 return out;
}
const roots=[];
for(let n=1;n<=12;n++)for(let m=1;n+m<=20;m++)for(const [A,B] of census(n,3))for(const [C,D] of census(m,4)){
 if(C.filter(x=>x%2).length===D.filter(x=>x%2).length)continue;
 const J=(a,b)=>Math.abs(a.reduce((s,x)=>s+2**x,0)-b.reduce((s,x)=>s+2**x,0));
 let x=J(A,B),y=J(C,D);while(y)[x,y]=[y,x%y];
 roots.push([n,m,x]);
}

if(JSON.stringify(roots)!=='[[7,10,7],[7,12,7],[9,10,7]]')throw Error('span census');
```

## Every higher moment order saves one eighth of the marked positions

For d≥2 append steps 8,16,32,… to P until it has d+1 factors. They exceed the preceding span and each doubles the existing support, keeping its initial cancellation. Extend R with steps coprime to 6, each larger than the preceding span. The only new multiplicative orders that can divide a P step are powers of two, all still excluded by R; the same valuation argument gives gcd (b−1)^(d+1). Hence the two templates need exactly 14·2^(d−2) marked positions rather than 16·2^(d−2). No general minimum above d=2, no reduction in slot length, and no automatic improvement in prime-weighted mixing is asserted. The universal templates need not preserve any specific simultaneous base-four/base-eight profile.
