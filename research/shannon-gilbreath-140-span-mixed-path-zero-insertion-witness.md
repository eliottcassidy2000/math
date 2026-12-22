# An actual zero-insertion vertex of the sharp 140-span mixed-path fixture

Extending [Hadamard's 140-span geometry and five one-insertion witnesses](https://github.com/eliottcassidy2000/math/blob/e6b973951160742079dc06b5e77f2c51f87fa2dc/research/hadamard-gilbreath-mixed-path-140-sharp-span.md), search five named tapes with the CRT wheel of primes through 29, presieve at primes through 2000, and verify each candidate using deterministic Miller–Rabin before testing extra positions. A zero-insertion witness was found at **32,434,958,201**, template 5, mask 15 in the cited zero-based path ordering. The ten consecutive primes are

```
32434958201, 32434958203, 32434958219, 32434958243, 32434958251, 32434958293, 32434958299, 32434958323, 32434958327, 32434958341
```

Their offsets are 0, 2, 18, 42, 50, 92, 98, 122, 126, 140, and the first-prime phase is 30 mod 77. Their successive half-gaps are (1,8,12,4,21,3,12,2,7); the interior absolute-difference apex is zero. This is an actual individual consecutive-prime realization of a sharp-span mixed-path tape, not a realization of every tape/phase pair or a proof of the leading Gilbreath wall.

## Independent exact certificate

Trial division was used independently of the search and checked every integer in the closed interval. The odd candidates at even offsets not selected have the following explicit proper divisors (odd offsets are even integers):
```
[[4,3],[6,83],[8,32203],[10,3],[12,7],[14,5],[16,3],[20,103],[22,3],[24,5],[26,7],[28,3],[30,13],[32,47353],[34,3],[36,11],[38,49367],[40,3],[44,5],[46,3],[48,241],[52,3],[54,5],[56,13],[58,3],[60,97],[62,41],[64,3],[66,36061],[68,7],[70,3],[72,19],[74,5],[76,3],[78,337],[80,11],[82,3],[84,5],[86,31],[88,3],[90,17],[94,3],[96,7],[100,3],[102,11],[104,5],[106,3],[108,13],[110,7],[112,3],[114,5],[116,23],[118,3],[120,7643],[124,3],[128,71],[130,3],[132,227],[134,5],[136,3],[138,7]]
```
All ten listed primes have no prime factor at most the square root. The following independent trial-division replay checks the full interval without relying on probabilistic primality.

```js
let x=32434958201,expected=[0,2,18,42,50,92,98,122,126,140],ps=[];
for(let p=2;p*p<=x+140;p++){
  let yes=true;for(let q of ps){if(q*q>p)break;if(p%q===0){yes=false;break}}
  if(yes)ps.push(p)
}
let actual=[];
for(let offset=0;offset<=140;offset++){
  if(!ps.some(p=>(x+offset)%p===0))actual.push(offset)
}
if(String(actual)!==String(expected))throw [expected,actual];
let r=actual.slice(1).map((v,i)=>(v-actual[i])/2);
while(r.length>1)r=r.slice(1).map((v,i)=>Math.abs(v-r[i]));
if(r[0]!==0||x%77!==30)throw Error("phase/apex");
```

Three archive mechanisms: [October continued-fraction last-dip residuals](https://github.com/eliottcassidy2000/math/commit/0bc10c71d65234987c66d30988d7b78f00baf506) motivate retaining a named candidate family rather than scanning unrelated windows; [Session 319 occupancy replay](https://github.com/eliottcassidy2000/math/commit/73052e143fe55ffdf2ffff773a4aab4320802c93) suggests the independent full-site verification; [Fano cyclic-mask folding](https://github.com/eliottcassidy2000/math/commit/07ec1710d823e7cdacaa522cd610c984c4478669) suggests compiling the literal small-residue constraints before expanding the physical search. This witness extends Hadamard's finite scan, not its sharp geometric lower bound.
