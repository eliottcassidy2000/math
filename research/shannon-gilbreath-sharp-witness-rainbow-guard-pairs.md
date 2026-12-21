# Sixty-nine rainbow pairs save sixty-nine CRT guards

Keep [Lagrange's sharp admissible 16-gap word](https://github.com/eliottcassidy2000/math/blob/1528d7ce88afcb794b5d87065ab51b16db038dae/research/lagrange-gilbreath-sharp-witness-guard-wheel-budget.md) with short positions (3,4,10) and its fixed phase 631618781 mod 6469693230. Relative to the small wheel through 29, **214 additional primes are necessary and sufficient if all additional primes must exceed 492**. The previous restriction to primes beyond the entire span needed 283.

Use half-offsets i=0,...,984; the true offsets are 2i and odd offsets are already eliminated by parity. Remove the 17 protected half-offsets and those covered by the fixed small wheel, leaving R with 283 sites. A new prime p>492 meets at most two half-offsets in any residue class. To cover two members of R they must differ by p. Such a class never hits a protected offset, as the two existing hits exhaust its capacity. Only 69 primes p occur as differences of this kind, so each prime gives at most one extra hit beyond its single-site allowance and at least 283−69=214 new primes are required.

Attainment requires more than counting those primes: they must hit **disjoint** pairs. The finite bipartite graph of long pairs has 964 edges, colored by their prime difference. The following certificate is a rainbow matching using all 69 colors. Each triple is (left half-offset,right half-offset,prime). Set the start residue to −2i modulo that prime on its pair. For the remaining 145 offsets, use distinct fresh primes greater than the span. The final protected system stays admissible by CRT; actual simultaneous prime values would still require Dickson's conjecture.

```js
const A=[[3,970,967],[13,966,953],[28,969,941],[34,963,929],[36,973,937],[39,958,919],[4,951,947],[18,895,877],[24,931,907],[96,949,853],[99,928,829],[25,936,911],[40,921,881],[61,948,887],[55,918,863],[1,840,839],[49,906,857],[133,960,827],[118,939,821],[66,925,859],[81,964,883],[90,913,823],[105,874,769],[168,979,811],[129,880,751],[165,904,739],[159,946,787],[103,900,797],[70,831,761],[193,894,701],[115,858,743],[46,819,773],[106,915,809],[190,873,683],[108,865,757],[48,739,691],[78,805,727],[63,796,733],[180,841,661],[195,826,631],[216,889,673],[141,784,643],[144,853,709],[204,823,619],[270,883,613],[138,745,607],[234,781,547],[330,871,541],[273,844,571],[243,820,577],[174,775,601],[249,748,499],[210,733,523],[64,783,719],[85,726,641],[151,804,653],[130,789,659],[250,843,593],[166,729,563],[256,855,599],[139,816,677],[124,771,647],[178,795,617],[244,801,557],[181,750,569],[301,888,587],[265,768,503],[91,600,509],[154,675,521]];
const short=new Set([3,4,10]),S=[0];
for(let i=0;i<16;i++)S.push(S.at(-1)+(short.has(i)?3:75));
const R=Array.from({length:985},(_,i)=>i).filter(i=>!S.includes(i)
 && [3,5,7,11,13,17,19,23,29].every(p=>(631618781+2*i)%p!==0));
const prime=n=>{for(let j=2;j*j<=n;j++)if(n%j===0)return false;return n>1;};
const E=R.flatMap(x=>R.filter(y=>y-x>492&&prime(y-x)).map(y=>[x,y,y-x]));
if(R.length!==283||E.length!==964||new Set(E.map(e=>e[2])).size!==69)
 throw Error('census');
if(A.length!==69||new Set(A.flatMap(e=>e.slice(0,2))).size!==138
 ||new Set(A.map(e=>e[2])).size!==69||A.some(([x,y,p])=>!R.includes(x)
 ||!R.includes(y)||y-x!==p||p<=492||!prime(p)))throw Error('certificate');
```

Three archive links: [Petersen matching reports](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-weighted-degree-summary-and-marked-port.md) distinguish an edge color from the named incidence it covers; [Zeckendorf divisor packing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/divisor-staircase-zeckendorf-packing-and-twin-sandwich-mark.md) makes the no-reuse condition an explicit packing problem; [the Gilbreath site/modulus frontier](https://github.com/eliottcassidy2000/math/blob/c4dedc3b209103cb6d05b69ce7afda05319842c1/research/shannon-gilbreath-hundred-panels-site-modulus-erasure-frontier.md) similarly distinguishes physical coverage from the available modulus. The restriction and input phase are essential to the claimed optimum. Smaller extra primes could give triples or longer classes and are not priced here.
