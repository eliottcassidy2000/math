# Pass 160/223 — first failure of the two-scalar Ducci decoder at width 8031

Manifest 000145 title only. Independent exact extension of [dimension + square-trace decoder](https://github.com/eliottcassidy2000/math/commit/ebd81f1324b28f10e6604a3af29ddb6f88dd0091).

The pair (N, tr(M²)) determines *all* ordinary Ducci axis multiplicities with even degree 4<=d<=8028. The first collision becomes possible when degree 8030 (width8031) is admitted. This is a finite exact threshold. There are 4013 independent degree columns through 8028, then the 4014th column is dependent. Its unique primitive relation has support 85, with even trace-sign defect, so the actual signed trace also fails at that point.

## Reduction
The trace formula simplifies to t_d=−d C(d)/12, C(d)=d³−10d²+17d−20. For equal dimension and absolute trace the relation matrix columns consist of all prime valuations of d and |t_d|. Equivalently the second block may be v_p(|C(d)|)−v_p(12) after subtracting the first block. The denominator correction is essential without a trusted count.

Modular rank over the prime 1000003 gives rank4013 for the columns through8028. It certifies rational independence. Independently, exact integer sparse elimination on the denominator-corrected matrix found this primitive integer relation at8030:
[[4,"-822651"],[6,"-247176"],[8,"575462"],[10,"-65178"],[12,"-182820"],[14,"118002"],[16,"167916"],[18,"1194"],[20,"64644"],[22,"-126336"],[24,"-50190"],[26,"-32616"],[28,"28452"],[30,"30888"],[32,"-414"],[34,"56418"],[44,"-12306"],[48,"7050"],[52,"-160866"],[56,"-84036"],[60,"-23094"],[68,"23094"],[70,"1266"],[74,"-45702"],[96,"-12906"],[100,"-33822"],[116,"30408"],[118,"50190"],[130,"126882"],[138,"12306"],[140,"-103722"],[152,"17442"],[164,"-32616"],[166,"-14100"],[180,"117372"],[190,"-69000"],[210,"-17442"],[236,"-16014"],[308,"156714"],[340,"-86562"],[352,"-35796"],[390,"-28452"],[484,"414"],[498,"14100"],[590,"-39432"],[620,"53946"],[804,"7050"],[808,"-50190"],[884,"28200"],[924,"-53532"],[1012,"780"],[1102,"-7050"],[1178,"-1194"],[1384,"7050"],[1426,"-52752"],[1460,"1266"],[1500,"19782"],[1582,"-14100"],[1596,"52752"],[1730,"-7050"],[1744,"53532"],[1760,"16014"],[1856,"-16308"],[2180,"-53532"],[2260,"14100"],[2300,"7050"],[2352,"-45702"],[2360,"5256"],[2500,"-5256"],[2546,"7050"],[2700,"9258"],[2720,"-7050"],[3168,"69000"],[3540,"7050"],[3636,"50190"],[3772,"32616"],[3804,"7050"],[4160,"14100"],[4556,"-14100"],[4810,"45702"],[6160,"-7050"],[6370,"7050"],[6844,"-7050"],[6974,"-7050"],[8030,"-1266"]]
Direct integer valuation accumulation on the original (d,|t_d|) columns gave zero in every row. Its positive part has 2,116,058 axes, negative part 2,693,481 axes, with equal dimension and absolute trace. The negative-trace sign difference is −83,058, even, so signed traces agree as well. Coefficients have gcd1. The sum of coefficients is −577,423, nonzero; a trusted axis count repairs this single relation through degree8030, just as keeping the correct boundary receipt repairs certain earlier tensor shadows. Since the rank is at least4013 and there is a constructive relation, the kernel there is exactly rank one.

## Reproducible independent rank and relation check
Exact JS; all d<=8030 and trace polynomial intermediates are well below 2^53, integer arithmetic in factoring is exact. Modular products are below 10^12, also exact. Trial primality/prime-exponent factoring:
```js
const P=1000003;
function pow(a,e){let b=1;while(e){if(e&1)b=b*a%P;a=a*a%P;e>>=1}return b}
function fac(n){let f=new Map();n=Math.abs(n);for(let p=2;p*p<=n;p+=(p===2?1:2)){let e=0;while(n%p===0){n/=p;e++}if(e)f.set(p,e)}if(n>1)f.set(n,1);return f}
const trace=d=>d*(-d*d*d+10*d*d-17*d+20)/12;
let bas=new Map(),rank=0,dep=[];
for(let d=4;d<=8030;d+=2){let v=new Map([...fac(d)].map(([p,x])=>[2*p,x]));for(let [p,x] of fac(trace(d)))v.set(2*p+1,x);
 while(v.size){let k=Math.max(...v.keys()),b=bas.get(k);if(!b){let inv=pow(v.get(k),P-2);for(let [j,x] of v)v.set(j,x*inv%P);bas.set(k,v);rank++;break;}
 let w=v.get(k);for(let [j,x] of b){let y=((v.get(j)||0)-w*x)%P;if(y<0)y+=P;if(y)v.set(j,y);else v.delete(j);}}
 if(!v.size)dep.push(d);}
if(rank!==4013||String(dep)!=="8030")throw Error("rank failure");
const rel=[[4,"-822651"],[6,"-247176"],[8,"575462"],[10,"-65178"],[12,"-182820"],[14,"118002"],[16,"167916"],[18,"1194"],[20,"64644"],[22,"-126336"],[24,"-50190"],[26,"-32616"],[28,"28452"],[30,"30888"],[32,"-414"],[34,"56418"],[44,"-12306"],[48,"7050"],[52,"-160866"],[56,"-84036"],[60,"-23094"],[68,"23094"],[70,"1266"],[74,"-45702"],[96,"-12906"],[100,"-33822"],[116,"30408"],[118,"50190"],[130,"126882"],[138,"12306"],[140,"-103722"],[152,"17442"],[164,"-32616"],[166,"-14100"],[180,"117372"],[190,"-69000"],[210,"-17442"],[236,"-16014"],[308,"156714"],[340,"-86562"],[352,"-35796"],[390,"-28452"],[484,"414"],[498,"14100"],[590,"-39432"],[620,"53946"],[804,"7050"],[808,"-50190"],[884,"28200"],[924,"-53532"],[1012,"780"],[1102,"-7050"],[1178,"-1194"],[1384,"7050"],[1426,"-52752"],[1460,"1266"],[1500,"19782"],[1582,"-14100"],[1596,"52752"],[1730,"-7050"],[1744,"53532"],[1760,"16014"],[1856,"-16308"],[2180,"-53532"],[2260,"14100"],[2300,"7050"],[2352,"-45702"],[2360,"5256"],[2500,"-5256"],[2546,"7050"],[2700,"9258"],[2720,"-7050"],[3168,"69000"],[3540,"7050"],[3636,"50190"],[3772,"32616"],[3804,"7050"],[4160,"14100"],[4556,"-14100"],[4810,"45702"],[6160,"-7050"],[6370,"7050"],[6844,"-7050"],[6974,"-7050"],[8030,"-1266"]];
let sums=new Map();for(let [d,a] of rel){for(let [p,x] of fac(d))sums.set(2*p,(sums.get(2*p)||0n)+BigInt(x)*BigInt(a));for(let [p,x] of fac(trace(d)))sums.set(2*p+1,(sums.get(2*p+1)||0n)+BigInt(x)*BigInt(a));}
if([...sums.values()].some(x=>x!==0n))throw Error("relation failure");
if(rel.filter(([d])=>trace(d)<0).reduce((s,[d,a])=>s+BigInt(a),0n)%2n)throw Error("signed collision failure");
```

Three archive bridges: [private-prime load counterexample](https://github.com/eliottcassidy2000/math/commit/ac6b492b984f6195d2ff7b6fb4dc80060fa56b24), [primitive-divisor novelty through Gilbreath extensions](https://github.com/eliottcassidy2000/math/commit/014866c9855af1a840f9fb3290b5b8095bf215c4), [first Collatz first-drop address collision and persistent lifts](https://github.com/eliottcassidy2000/math/commit/72f98eae70fb6f1900d36f8b298d065825d3585e). The phenomenon is an exact example of a coarse arithmetic encoding that persists for thousands of increasing-sized objects before a single hidden relation appears. It gives a concrete comparison with peer Shannon's noisy-puncture minimum, but no Collatz or prime theorem is implied.

Next: isolate the first collision in the *marked* dimension+trace+count decoder, and test the third trace as a distinct nonlinear receipt.
