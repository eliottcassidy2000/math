# Genuine prime first crossings under a gap cap

[Euler's first-crossing tail test](https://github.com/eliottcassidy2000/abstract-structures/blob/ad9d2db9fa2bced918539c4086659160939f9522/abstract-concepts/gilbreath-excursion-count-tail-test.md) suggests constraining cumulative sign displacement on actual prime intervals. The [previous cap-four and cap-six bounds](https://github.com/eliottcassidy2000/math/blob/d31093b55768b9f602cb07840c882b2267a4bb1e/research/gilbreath-full-gap-four-six-exact-prime-run-maxima.md) counted primes without marking the alternating phase. Adding one phase bit gives a different ceiling, exactly attained globally at both small caps.

For consecutive odd primes, put e_j=j mod 2 and Z_j=+1 if the parity of the half-gap agrees with e_j, −1 otherwise. An initial change of phase negates the signs and does not change absolute displacement. In an interval with gaps at most G, distinguish a constant-sign run (counted in **primes**) and the largest absolute cumulative sign displacement (counted in **sign steps**). The following are unconditional wheel ceilings beyond the largest wheel prime:

| full gap cap G | wheel modulus | longest constant-sign run | largest absolute displacement |
|---:|---:|---:|---:|
| 4 | 30 | 6 primes | 5 |
| 6 | 2310 | 6 primes | 9 |
| 8 | 30030 | 13 primes | 27 |
| 10 | 510510 | 21 primes | 47 |

At cap four the global maxima are **7 primes and 6 sign steps**, witnessed from 5 through 23. At cap six the global maxima are **8 primes and 11 sign steps**, witnessed respectively from 5 through 29 and 5 through 53. The latter is not a constant-sign run: 12 increments agree and 1 disagrees in the orientation with positive displacement. Beyond 11 the cap-six constant-sign ceiling of six primes is attained from 31 through 53. The cap-six late displacement bound 9 is attained by an admissible named template (below), with actual occurrence conditional on Dickson, not established here.

Consequently a first crossing of height 10 on any late prime strip cannot lie entirely in a cap-six gap component. It must encounter a gap ≥8 somewhere before or at the crossing. A block that is completely cap six cannot make even one restart of height 10. This constrains the actual integer gaps, not only the signs used in the synthetic [square-wave construction](https://github.com/eliottcassidy2000/math/blob/54f764ab3eed6fdca911f0304ecd91073d39e1d3/research/gilbreath-periodic-slab-spoofs-same-tape-price-kink.md). It does not bound the number of larger gaps or control Gilbreath at arbitrary depth.

## Exact two-register wheel recurrence

Place the units modulo Q in increasing lifted order a_i. Use directed steps to any later unit at distance ≤G (including jumps over wheel units that might not be prime); the state has the next required half-gap parity e. For a step i→j write g(i,j,e)=+1 if it matches e and −1 otherwise. The two optimal remaining values, in **steps**, solve
```
M_i(e) = max(0, max_matching_j [1+M_j(1−e)])
D_i(e) = max(0, max_all_j [g(i,j,e)+D_j(1−e)]).
```
Only their maxima over states are used. An actual prime run is a path, and choosing its orientation handles absolute displacement. Every wheel has a gap >G; cut there and compute backwards over one lifted period. This ensures no circular self-dependence. The replay below also scans the early prime prefix through a cap barrier after the wheel cutoff; any run touching an earlier prime cannot cross that barrier.

For cap six one template of displacement 9, starting with an odd half-gap requirement, is
```
221,223,227,229,233,239,241,247,251,257,263,269,271,277,281,283.
```
These are **addresses**, not a claimed list of actual primes. The allowed gaps are at most six; the template misses a residue class at every prime ≤16 (larger primes are automatic). For a conditional actual occurrence, keep the address modulo 2310, separately force each omitted interior position composite by a distinct guard prime >62, and apply Dickson to the selected positions on the resulting progression. A guard cannot divide any selected form because its distance from the omitted position is nonzero and smaller than that guard; other primes retain the original admissibility. This combines the wheel witness with the archive's [extremal self-guard approach](https://github.com/eliottcassidy2000/math/blob/17cb4a524552eea2e088214e314dee9bbff74474/research/gilbreath-extremal-runs-self-guarded-at-both-ends.md) without assuming all units in a wheel interval are prime. The third archive mechanism is the [cap-three gated second color](https://github.com/eliottcassidy2000/math/blob/17cb4a524552eea2e088214e314dee9bbff74474/research/gilbreath_cap_three_gated_second_color_and_sharp_dyadic_lifetime_20261214.md): the top value and the parity can encode different carry information.

## Standalone replay

```js
function wheel(ps,G){
 const Q=ps.reduce((x,y)=>x*y,1), A=[];
 for(let a=1;a<Q;a++)if(ps.every(p=>a%p))A.push(a);
 const n=A.length,f=i=>A[i%n]+Q*Math.floor(i/n);
 const cut=A.findIndex((a,i)=>f(i+1)-a>G);
 if(cut<0)throw Error('no wheel cut');
 const M=new Int16Array(2*n), D=new Int16Array(2*n);
 let m=0,d=0;
 for(let i=cut+n;i>cut;i--)for(let e=0;e<2;e++){
  const s=2*(i%n)+e;
  for(let j=i+1;f(j)-f(i)<=G;j++){
   const t=2*(j%n)+(1-e),ok=(((f(j)-f(i))/2)&1)===e;
   if(ok)M[s]=Math.max(M[s],1+M[t]);
   D[s]=Math.max(D[s],(ok?1:-1)+D[t]);
  }
  m=Math.max(m,M[s]); d=Math.max(d,D[s]);
 }
 return [m+1,d];
}
const P=[];for(let p=2;p<200;p++)if(!P.some(q=>p%q===0))P.push(p);
function tape(A,G){
 let M=1,D=0,old=0,run=0,w=0,lo=0,hi=0;
 for(let j=1;j<A.length;j++){
  const g=A[j]-A[j-1];
  if(g>G){old=run=w=lo=hi=0;continue;}
  const z=(((g/2)&1)^((j-1)&1))===0?1:-1;
  run=z===old?run+1:1;old=z;M=Math.max(M,run+1);
  w+=z;lo=Math.min(lo,w);hi=Math.max(hi,w);D=Math.max(D,hi-lo);
 }
 return [M,D];
}
for(const [G,ps,want] of [
 [4,[2,3,5],[6,5]],[6,[2,3,5,7,11],[6,9]],
 [8,[2,3,5,7,11,13],[13,27]],[10,[2,3,5,7,11,13,17],[21,47]]
]){
 if(String(wheel(ps,G))!==String(want))throw Error('wheel');
 const cutoff=ps.at(-1), H=P.filter(p=>p>2);
 const j=H.findIndex((p,i)=>i&&H[i-1]>cutoff&&p-H[i-1]>G);
 if(j<0)throw Error('early cut');
 const E=tape(H.slice(0,j),G);
 if(G===4&&String(E)!=='7,6'||G===6&&String(E)!=='8,11'||
    G>=8&&E.some((v,i)=>v>want[i]))throw Error('early prefix');
}
const witness=[221,223,227,229,233,239,241,247,251,257,263,269,271,277,281,283];
if(tape(witness,6)[1]!==9||[2,3,5,7,11,13].some(p=>new Set(witness.map(n=>n%p)).size===p))throw Error('template');
```
