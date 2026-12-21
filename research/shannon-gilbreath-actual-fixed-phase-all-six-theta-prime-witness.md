# Fixed-wheel actual prime theta: all six corners certified

2026-12-21 Shannon. Completes the common phase 271 mod 2310 occurrence problem for the six-entry theta board of [Neményi](https://github.com/eliottcassidy2000/math/blob/f59e89aedc244bce431c21b9cc8304fb994b1abd/research/nemenyi-gilbreath-actual-prime-theta-board-three-torsion.md), using [Hadamard's fixed-phase upper-middle hit](https://github.com/eliottcassidy2000/math/blob/6237e9a0f29e41fae171f2b6f066d8a4aae51633/research/gilbreath-actual-fixed-phase-missing-crown-3263615436-prime-witness.md), and the [earlier modular repair frontier](shannon-gilbreath-actual-theta-modular-repair-and-fault-budget.md).

**The final missing tape 3263453436 occurs on eleven consecutive primes at**
```
root = 4866539916389191
j = 2106727236532
root = 271 + 2310 j
```
The exact prime offsets are 0,6,10,22,28,36,46,52,60,66,78. Fourth row 111111, literal mod-three label 1. The five omitted wheel offsets 12,18,40,42,76 are divisible by 13,37,31,17,17, respectively. No other offset can be prime, by the wheel and parity. Exact trial division through floor(sqrt(root+78))=69,760,589 proved primality of every retained site. This is unconditional, not a Dickson lift.

## All six in the common phase

```
4866539916389191  3263453436  z=1
 308138266721941  3263615436  z=2
    118168431421  3263435436  z=0
     93181304641  5423453436  z=0
     93592581661  5423615436  z=1
    328201591681  5423435436  z=2
```

The board of labels is (1,2,0) above (0,1,2). Eliminating the shared suffix variables forces w1−w0=w2−w1=w0−w2, so the integral relation has exactly Z/3 torsion. The common phase condition is now fully certified, not just repaired formally. The roots are **not** in actual additive row-plus-column placement: their row differences are 4866446735084550, 308044674140280, -210033160260. In particular no simultaneous one-parameter arithmetic construction is asserted. The original six-corner 3x3 hexagon also still has two missing tape types, distinct from this theta success.

The [aggregate nonlinear marginal theorem](shannon-gilbreath-repeated-hexagon-aggregate-nonlinear-marginal-smith.md) now applies to this common-phase actual-block bank by swapping distinguished shores: at all K independent choices, rank 7K−1 and exactly Z/3; named choices have (Z/3)^K. This does not claim concatenation into one prime tape.

## Independent exact witness replay

The following odd-only sieve exhausts primes up to the largest root's square-root cutoff. At each root it computes the full set of even-position prime offsets and an explicit least odd-prime divisor at every other even offset. Odd positions are even numbers greater than two. It checks each tape, all four rounds, and the root phase. Every integer here is below 2^53, including all modular products used for divisor testing; no approximate primality inference is involved.

```js
const roots=[4866539916389191,308138266721941,118168431421,93181304641,93592581661,328201591681],words=["3263453436","3263615436","3263435436","5423453436","5423615436","5423435436"];
const cap=Math.floor(Math.sqrt(Math.max(...roots)+78)),s=new Uint8Array((cap>>1)+1),pr=[];
for(let p=3;p<=cap;p+=2)if(!s[p>>1]){pr.push(p);if(p*p<=cap)for(let q=p*p;q<=cap;q+=2*p)s[q>>1]=1}
if(cap!==69760589||pr.length+1!==4104898)throw Error("sieve count");
for(let i=0;i<roots.length;i++){let n=roots[i],f=Array(40).fill(0);
for(let p of pr){if(p*p>n+78)break;let r=n%p;for(let j=0;j<40;j++)if(!f[j]&&(r+2*j)%p===0)f[j]=p}
let actual=[];for(let j=0;j<40;j++)if(!f[j])actual.push(2*j);
let g=actual.slice(1).map((x,j)=>(x-actual[j])/2),row=g;
for(let k=0;k<4;k++)row=row.slice(1).map((x,j)=>Math.abs(x-row[j]));
if(g.join("")!==words[i]||row.join("")!=="111111"||n%2310!==271)throw Error("witness mismatch");
console.log({n,primeOffsets:actual,word:g.join(""),label:(g[2]-g[5]+3)%3,compositeFactors:f.map((p,j)=>p?[2*j,p]:null).filter(Boolean)});
}
```

Replay output (all six independently verified in one sieve):

[{"n":4866539916389191,"cap":69760589,"primeOffsets":[0,6,10,22,28,36,46,52,60,66,78],"word":"3263453436","label":1,"compositeFactors":[[2,3],[4,5],[8,3],[12,13],[14,3],[16,7],[18,37],[20,3],[24,5],[26,3],[30,7],[32,3],[34,5],[38,3],[40,31],[42,17],[44,3],[48,11],[50,3],[54,5],[56,3],[58,7],[62,3],[64,5],[68,3],[70,11],[72,7],[74,3],[76,17]]},{"n":308138266721941,"cap":17553867,"primeOffsets":[0,6,10,22,28,40,42,52,60,66,78],"word":"3263615436","label":2,"compositeFactors":[[2,3],[4,5],[8,3],[12,17],[14,3],[16,7],[18,23],[20,3],[24,5],[26,3],[30,7],[32,3],[34,5],[36,19],[38,3],[44,3],[46,13],[48,11],[50,3],[54,5],[56,3],[58,7],[62,3],[64,5],[68,3],[70,11],[72,7],[74,3],[76,29]]},{"n":118168431421,"cap":343756,"primeOffsets":[0,6,10,22,28,36,42,52,60,66,78],"word":"3263435436","label":0,"compositeFactors":[[2,3],[4,5],[8,3],[12,13],[14,3],[16,7],[18,45319],[20,3],[24,5],[26,3],[30,7],[32,3],[34,5],[38,3],[40,61],[44,3],[46,37],[48,11],[50,3],[54,5],[56,3],[58,7],[62,3],[64,5],[68,3],[70,11],[72,7],[74,3],[76,31]]},{"n":93181304641,"cap":305256,"primeOffsets":[0,10,18,22,28,36,46,52,60,66,78],"word":"5423453436","label":0,"compositeFactors":[[2,3],[4,5],[6,31],[8,3],[12,593],[14,3],[16,7],[20,3],[24,5],[26,3],[30,7],[32,3],[34,5],[38,3],[40,389],[42,103],[44,3],[48,11],[50,3],[54,5],[56,3],[58,7],[62,3],[64,5],[68,3],[70,11],[72,7],[74,3],[76,37]]},{"n":93592581661,"cap":305929,"primeOffsets":[0,10,18,22,28,40,42,52,60,66,78],"word":"5423615436","label":1,"compositeFactors":[[2,3],[4,5],[6,13],[8,3],[12,11497],[14,3],[16,7],[20,3],[24,5],[26,3],[30,7],[32,3],[34,5],[36,269],[38,3],[44,3],[46,19],[48,11],[50,3],[54,5],[56,3],[58,7],[62,3],[64,5],[68,3],[70,11],[72,7],[74,3],[76,35507]]},{"n":328201591681,"cap":572888,"primeOffsets":[0,10,18,22,28,36,42,52,60,66,78],"word":"5423435436","label":2,"compositeFactors":[[2,3],[4,5],[6,727],[8,3],[12,37],[14,3],[16,7],[20,3],[24,5],[26,3],[30,7],[32,3],[34,5],[38,3],[40,293129],[44,3],[46,85991],[48,11],[50,3],[54,5],[56,3],[58,7],[62,3],[64,5],[68,3],[70,11],[72,7],[74,3],[76,13]]}]

## Guard search

The [five-guard search principle](https://github.com/eliottcassidy2000/math/blob/6237e9a0f29e41fae171f2b6f066d8a4aae51633/research/gilbreath-actual-fixed-phase-missing-crown-3263615436-prime-witness.md) was run with alternative guard bank {13,17,23,31,37}. Its period is 5,830,201 in the index j, with 246 guarded residue classes. Starting at j=2,500,000,000, the scan made 440366 through-197 survivors, 24353 through-1030 survivors, and 37565 individual strong base-two probable-prime rejection tests before the exact hit. The search uses only these tests to discard composites; its entire final tuple was proved prime by exhaustive trial division. Its actual guard cost is four, with 23 unused by the omitted sites. The previous four-menu searches were exhausted below j=10^12, independently of the alternative five-menu search.

This is a certificate of existence in a subset of residue classes, not a minimality assertion. It joins the mod-13 rectangular obstruction, private derivative contact, and arithmetic third-shore label in an unconditional prime-block bank. No proof of the general Gilbreath conjecture follows.
