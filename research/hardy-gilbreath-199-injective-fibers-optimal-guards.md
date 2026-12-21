# At prime 199 the nine-gap obstruction has one absolute guard

In the nine-gap span-29 model from the true prefix ending at 199, [Shannon's quotient](https://github.com/eliottcassidy2000/math/blob/1fa1a40a3e3bb40cba6d1f73f0ca3d90b2718046/research/shannon-gilbreath-exact-terminal-quotient-span-semiring.md) and [Heraclitus's inverse fibers](https://github.com/eliottcassidy2000/math/blob/7d6b362a98919e444bbba9c42d543fe342dd7551/research/heraclitus-gilbreath-nine-gap-terminal-quotient-bad-fibers-injective.md) isolate 37 unsafe tapes. I independently regenerated them by fixed-parity subdivision, and inverted the quotient as a cross-check. Their guard minima are:

| Guard type | Minimum | All optima or count |
|---|---:|---|
| Absolute endpoint exclusion | 1 | ban **207** |
| Global divisibility | 1 | use **3** or **23** |
| Named rank/divisor pair | 2 | exactly **14** banks |

Every optimum is unchanged if the span is pinned at 29 (endpoint 257), even though that removes nine unsafe tapes. The sole span-27 failure first fails at the fifth gap; globally 33 unsafe tapes first fail there and four first fail at the ninth gap. The absolute exclusion and the divisor tests are different: 207=9·23 appears at different ranks, so two named comparisons are needed even though one underlying endpoint suffices.

## Short guard certificate

In [Riemann's three fifth-gap families](https://github.com/eliottcassidy2000/math/blob/6f82991a3fcd8f6fb532e80512cf660912379e7a/research/riemann-gilbreath-prime-199-nine-gap-unsafe-cones.md), the prefixes 1111, 2111 and 4111 reach 207 at ranks 4, 3 and 1 respectively. The four terminal-only exceptions also reach 207 (rank 3 or 4). Thus forbidding 207, or globally checking either prime divisor of 207, suffices. For the opposite direction these three exact-span tapes suffice:
```
4 1 1 1 17 1 1 1 2    ->    207 209 211 213 247 249 251 253 257
1 1 1 1 19 2 1 2 1    ->    201 203 205 207 245 249 251 255 257
2 1 1 1 19 2 1 1 1    ->    203 205 207 209 247 251 253 255 257
```
Their composite endpoint sets intersect only at 207, their prime-divisor sets only at {3,23}, and their ranked prime-divisor sets have empty intersection. Each has a nonbinary bottom by a literal fold. For a ranked upper bound take rank 1 mod 3 and rank 3 mod 23, for example.

## Verify all 14 optima from the bad quotient

Use `transport`, `quotientMasks`, and the old edge in Shannon's pinned replay. The inverse generates only bad input tapes. The same loop over ranked pairs is then used on both the full and pinned families.
```js
const R=quotientMasks(9,29),bad=[];
function inv(c,s,w){
 if(!c.length){if(!s)bad.push(w);return;}
 const x=c.charCodeAt(0);if(!x||x+c.length-1>s)return;
 function branches(i,u){
  if(i+1===c.length){inv(u,s-x,[...w,x]);return;}
  const a=c.charCodeAt(i),b=c.charCodeAt(i+1);
  branches(i+1,u+String.fromCharCode(a+b));
  if(b&&a>=b)branches(i+1,u+String.fromCharCode(a-b));
 }
 branches(0,"");
}
for(const [c,m] of R.states)if(transport(c,edge).some(x=>x>1))
 for(let s=27;s<=29;s++)if(m>>s&1)inv(c,s,[]);
const primes=[];
for(let q=2;q<=257;q++)if(primes.every(p=>q%p))primes.push(q);
const options=(w,mode)=>{
 let z=199;const a=new Set;
 w.forEach((x,i)=>{z+=2*x;
  const d=primes.filter(p=>p!==z&&z%p===0);
  if(mode==="A"&&d.length)a.add(String(z));
  if(mode==="D")for(let q of d)a.add(String(q));
  if(mode==="R")for(let q of d)a.add((i+1)+":"+q);
 });
 return a;
};
function test(B){
 const checks={};
 for(const mode of ["A","D","R"]){
  const h=B.map(w=>options(w,mode)),S=[...new Set(h.flatMap(x=>[...x]))].sort();
  checks[mode]=S.filter(x=>h.every(y=>y.has(x)));
  if(mode==="R"){
   const pairs=[];
   for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++)
    if(h.every(y=>y.has(S[i])||y.has(S[j])))pairs.push(S[i]+","+S[j]);
   checks.pairs=pairs;
  }
 }
 return checks;
}
const A=test(bad),B=test(bad.filter(w=>w.reduce((a,b)=>a+b,0)===29));
if(bad.length!==37||A.A.join()!=="207"||A.D.join()!=="23,3"||
 A.R.length||A.pairs.length!==14||JSON.stringify(A)!==JSON.stringify(B))throw Error("guards");
```

These guard minima are local and finite. The absolute endpoint 207 is not a substitute for the uniform startup wheel across other prefixes.
