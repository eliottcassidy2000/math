# One uncapped gap defeats cooling at depths 63 and 64

This addresses [Lagrange's one-gap extension question](https://github.com/eliottcassidy2000/math/blob/8988437d7d40942df5a43e12692a2dbb085be9a5/research/lagrange-gilbreath-cap-five-indispensable-wheel-and-span.md). It is a wheel-admissible construction, not an observed consecutive-prime run.

**Exact example.** In normalized half gaps let B=15451321233421534332435154353132 (read by digits). It has length 32 and sum 96. Insert one large half-gap H between B and a second copy. At depth 63, truncate the last digit of the second copy: the apex is H−36 for H≥38. At depth 64 keep both full copies: the apex is **13** for H≥49. Every other ordinary gap is at most 10.

Both words pass every prime wheel when H=19,399,284, and that is the *smallest* admissible positive H for the full duplicated word. More H work arbitrarily far out. Let S be the 33 half-offsets of B and M=96+H; the marked normalized offsets are S∪(M+S), with the same argument for a truncated second copy. For each prime 3 through 19 the only admissible shift is 0 mod p; this holds by the explicit mask table checked below. Their product is 4,849,845. For the first three positive multiples of this product modulus 29 rejects; the fourth passes 23,29,31. Every prime from 37 through 61 is automatically safe here: the shift mask below checks every shift at each such prime. Primes >66 cannot be exhausted by 66 sites. At 2 all ordinary offsets are even. Every shift congruent to this example modulo the product of odd primes through 61 preserves these checks, so the height at depth 63 is unbounded in the admissibility model.

**Why the giant gap disappears at one depth but not the other.** For one free input H every cell is eventually of the form aH+b with a in {0,1}. Adjacent equal slopes cancel and leave an absolute difference of intercepts. Adjacent unequal slopes give slope 1 and the intercept of the slope-1 parent minus that of the slope-0 parent. The slope recurrence is XOR, so the apex coefficient is binomial(d,i) mod 2 for depth d and marked input index i. Here i=32 survives at d=63 but vanishes at d=64. The intercept remains and is what prevents cooling at the dyadic depth. At mixed-slope comparisons one can record the least H making the predicted sign legal; the maximum over the staircase is a simultaneous threshold for the whole affine replay.

The covered local tests permit the word, but primality plus adjacency is not automatic. For each fixed admissible offset set one can use [a composite guard](https://github.com/eliottcassidy2000/math/commit/3503a31c43e481888c23db9a93bea27bbe66a518) followed by Dickson's conjecture to realize all the marks as consecutive primes. The construction neither gives that realization unconditionally nor disproves the leading-prime-2 wall.

```js
const B=[..."15451321233421534332435154353132"].map(Number);
function compile(A){let R=A.map(v=>v===null?[1,0]:[0,v]),K=0;
 while(R.length>1){const T=[];for(let i=0;i<R.length-1;i++){
  const [a,b]=R[i],[c,d]=R[i+1];
  if(a===c)T.push([0,Math.abs(b-d)]);
  else {const k=a?b-d:d-b;T.push([1,k]);K=Math.max(K,-k);}
 }R=T;}return [...R[0],K];}
const actual=[compile([...B,null,...B.slice(0,31)]),compile([...B,null,...B])];
if(JSON.stringify(actual)!=="[[1,-36,38],[0,13,49]]")throw Error("atlas");
const S=[0];for(const g of B)S.push(S.at(-1)+g);
const scan=(p,M)=>new Set([...S,...S.map(x=>M+x)].map(x=>x%p)).size<p;
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61];
const counts=P.map(p=>Array.from({length:p},(_,i)=>i).filter(m=>scan(p,m)).length);
if(String(counts)!=="1,1,1,1,1,1,1,15,13,13,37,41,43,47,53,59,61")throw Error(counts);
if(P.slice(0,7).some(p=>!scan(p,0)))throw Error("residue");
const M=4849845;
if([1,2,3].some(k=>scan(29,k*M))||P.some(p=>!scan(p,4*M)))throw Error("minimal shift");
```

The slope part is the old Rule 90 shadow; the intercept is a new read on that shadow. Projecting away the intercept would incorrectly report that the depth-64 obstacle has disappeared.
