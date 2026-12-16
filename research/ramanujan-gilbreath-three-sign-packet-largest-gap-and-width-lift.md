# The sharp largest-gap price of the three-sign cubic packet

The [sharp span calculation](https://github.com/eliottcassidy2000/math/blob/761ea9f592e66b7026d161bcea90e03e8bd85b69/research/gilbreath-three-sign-cubic-packet-sharp-prime-wheel-span.md) leaves a different aperture open: the longest *single* gap. It is the aperture relevant to consecutive-prime gap bounds. At width eight the smallest largest gap is 236 before arithmetic, and **272** after requiring prime-admissibility. The latter optimum is unique up to reflection, the same tape that minimizes span. The mod-three wheel alone raises the bound to 252; mod-three and mod-five together already reach 272. No larger wheel prime raises it.

## Finite certificate

Orient the gaps so the three minority comparison signs are negative. Number the source gap row zero, and divide by 2. Rows 1, 2 and 3 are ordinary positive differences. Write g,d,e for the first entries of rows 0,1,2, and u=(u0,...,u4) for row 3. Everything is strictly positive. Repeated prefix sums give the eighth half-gap
```
g + 7d + 21e + 15u0 + 10u1 + 6u2 + 3u3 + u4.
```
Thus a bound on that one gap bounds all eight parameters without an estimate for the span. As in the span proof, row 4 has signs (+,−,−,+) or its negative, row 5 is all positive, row 6 has opposite signs and row 7 is positive. Under half-gap cap 135, 67 oriented strict tapes satisfy these signs and none passes mod 3 and 5 together. Under cap 136, 78 satisfy them and just one passes both. It is (8,10,14,24,42,78,154,272) in gap units. Its offsets miss a class mod 7, all offsets are even, and nine offsets cannot cover a prime above seven. A direct check of the width-eight windows beginning at 3 or 5 disposes of the possible exception to the mod-three/mod-five sieve for actual consecutive primes.

```js
function search(cap,pr=[3,5]){
const W=[15,10,6,3,1], u=[0,0,0,0,0];let min=Infinity,minWheel=Infinity,min0=[],minW=[],tested=0,alive=0;
function test(s){
 let a=[...u], signs=[]; while(a.length>1){const d=a.slice(1).map((x,i)=>x-a[i]);if(d.includes(0))return;signs.push(d.map(Math.sign).join(","));a=d.map(Math.abs)}
 if(!["1,-1,-1,1","-1,1,1,-1"].includes(signs[0])||signs[1]!=="1,1,1"||!["1,-1","-1,1"].includes(signs[2])||signs[3]!=="1")return;
 for(let g=1;g+7+21+s<=cap;g++)for(let d=1;g+7*d+21+s<=cap;d++)for(let e=1;g+7*d+21*e+s<=cap;e++){
   const span=g+7*d+21*e+s;
   let U=[...u];for(const x of [e,d,g]){let B=[x];for(const y of U)B.push(B.at(-1)+y);U=B}
   const v=[0];for(const y of U)v.push(v.at(-1)+2*y);if(U.at(-1)!==span)throw Error("s");
   if(span<=min){if(span<min)min0=[];min=span;min0.push([U,v,signs])}
   tested++;if(pr.some(p=>new Set(v.map(x=>x%p)).size===p))continue;
   alive++;if(span<=minWheel){if(span<minWheel)minW=[];minWheel=span;minW.push([U,v,signs])}
 }
}
function rec(i,s){if(i===5){test(s);return}const reserve=W.slice(i+1).reduce((a,b)=>a+b,0);for(let x=1;29+s+W[i]*x+reserve<=cap;x++){u[i]=x;rec(i+1,s+W[i]*x)}}
rec(0,0);return {cap,min,min0,minWheel,minW,tested,alive}}
for (const cap of [117,118,135,136]) {const x=search(cap); console.log(cap,x.tested,x.alive,x.minWheel,x.minW);}
```

## Transfer to the full-rank minimum-sign sector at wider dyadic widths

In the [frozen cost equality case](https://github.com/eliottcassidy2000/math/blob/6afdd3ebde70bd5fde1a9b2f3dc9e59223da0641/research/gilbreath-zero-mixed-rank-exact-sign-cost.md), at full single rank all negatives pay for the mandatory alternating runs on odd backward rows through P−5; there is no budget for a negative on an even backward row or on the last two backward rows. Accordingly the first three forward rows have positive signs throughout. At forward height 4 the mandatory runs have length four, and the two signed inputs duplicated from the previous even backward row have opposite signs: they descend from a mandatory length-two alternating run one row earlier. Alternating the four outputs therefore requires the sign pattern (+,−,−,+) or its negative. At forward height 6 the mandatory length-two alternation has exactly one negative; at heights 5 and 7 all signs are positive. These positions are aligned at source starts 0,8,16,... (the binary backward masks are P−1−h). Thus every aligned block of eight gaps inherits the three-sign cubic tape condition, regardless of whether the full probe also cancels higher moments.

For consecutive odd primes in this sector, orient the tape in increasing-gap order and use its first block. For half-gaps x, the strict first three difference rows imply, for i ≥ 7,
```
x_i − x_7 ≥ (i−7) + (binom(i,2)−21) + (binom(i,3)−35).
```
Indeed the first two difference rows start at ≥1, and the third differences are all ≥1; after subtracting the corresponding degree-three sequence the remainder is nondecreasing. Hence the largest gap is at least 272 plus twice the right-hand side at i=P−1, in particular **1296 at width 16**. This is a cubic lower bound in the full-rank minimum-sign sector, not a bound on other rank strata or general Gilbreath rows.

## Consecutivity is a separate test

The independent [explicit composite-cover progression](https://github.com/eliottcassidy2000/math/blob/6334b5dc0da6dc773412ef78be43d0182f9de8c6/research/gilbreath-three-sign-cubic-prime-wheel-full-cover.md) retains endpoint admissibility while forcing every interior nonendpoint composite. Dickson's prime-tuples conjecture would therefore supply actual consecutive copies of the width-eight tape, but its finite search found none. The gap bound above gives a separate necessary test, especially at wider width; it is not an unconditional existence or nonexistence theorem.

Archive comparison: the [June boundary-moment packet ledger](https://github.com/eliottcassidy2000/math/blob/cdcc409d924ed2042443d988892ffef0ced4ce71/07-reflections/lrc14-boundary-moment-packet-ledger-codex-s154.md) already separates a finite chart's accepted residue marks from global coverage. Here the exact missing mark is primality on the nine forms after assigning the interior CRT constraints. [Odlyzko's primary paper](https://doi.org/10.1090/S0025-5718-1993-1192979-9) distinguishes large-gap influence on difference rows from claims at the leading wall; none of the arguments above proves the conjecture.
