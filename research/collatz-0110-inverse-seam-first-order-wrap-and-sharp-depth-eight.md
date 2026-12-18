# The first 0110 inverse seam wrap holds the cost flat at five steps

Extend the [entry-free seam minima](https://github.com/eliottcassidy2000/math/blob/36a1f316ccc50ed676ef6a4aec8fa5ae732bc6b9/research/weil-collatz-entry-free-band-seam-minima.md) for pairs that both follow forward word 122 on the band record 0→1→1→0. Keep both starts and the actual earlier sites in the lowest band [m,2m), with integer m≥4. The least initial gap and first base at each marked inverse depth are exact:

| Depth | Least gap | First base | Lower start | Backward words from lower/upper start |
|---:|---:|---:|---:|---|
|1|192|918|1643|1 / 1|
|2|576|2742|4907|12 / 12|
|3|1728|8502|15275|121 / 121|
|4|5184|24054|42923|1212 / 1212|
|5|5184|24054|42923|12122 / 12121|
|6|36288|164022|291755|121221 / 121212|
|7|82944|397302|711659|1212212 / 1212122|
|8|362880|1796982|3231083|12122121 / 12121221|

A fifth inverse step does **not** multiply the minimum by three. At base 24054 the two paths are
```
42923 ← 28615 ← 38153 ← 25435 ← 33913 ← 45217
48107 ← 32071 ← 42761 ← 28507 ← 38009 ← 25339 .
```
The sites 33913 and 38009 straddle the inverse cut (3m+1)/2. Their residues mod 3 are 1 and 2 respectively, exactly the marks requiring inverse exponents 2 and 1. The order flips at the fifth step, so this is **not** a common-word gap chain. Keeping the order bit and each endpoint's named ternary residue is enough to explain the plateau.

## Why the minimization has no hidden bound on the base

The incoming exponents in [m,2m) are necessarily 1 or 2: other divisors land below m. The forward 0110 word 122 gives exactly x≡43 mod64 and ceil((16m−5)/9)≤x≤2m−1 for m≥4. For a fixed inverse word of length d, write its intermediate coordinates (P_i x−C_i)/3^i, with P_i a power of two. Choose the joint source residue x_a from the forward mod64 register and the final inverse congruence modulo 3^d. Intermediate integrality follows by reducing the final congruence, and intermediate oddness follows by inversion. This defines one class modulo L=64·3^d. In a pair of words the initial gap is fixed modulo L by the difference of the two residues. To prove a global minimum ≤L, only the least positive representative for each pair is needed: a missing representative has no other candidate at most L. The table supplies a witness within L at each depth.

For each candidate set x=x_a+Lj. Every marked orbit site is an odd affine function z(j). Its band condition is precisely m in the interval [(z(j)+1)/2,z(j)]. Add m≥4 and the cap m≤(9x+5)/16; the other forward lower constraint is already insured by the upper start being in the initial band. Compatibility is the intersection of all inequalities “lower bound ≤ upper bound,” each *linear* in j. Solve it exactly with floor/ceiling, with no height cutoff. Every lower bound on m is nondecreasing in j, so the least permissible j gives the earliest base for that ordered pair. The replay proves exact minima and their first bases simultaneously.

Three ingredients from the archive: the [least-quasiperiod sidecar](https://github.com/eliottcassidy2000/abstract-structures/blob/6bd287b29aa9328b59272906bcae3ea2b03ee41f/concepts/cross-fold-seams/collatz-growing-seam-least-quasiperiod.md) keeps the interval with the residue, the [swap-cube ternary test](collatz-independent-swap-join-cubes-primitive-ternary-budget.md) separates a common predecessor word from individual predecessors, and the [square-sum reflection transform](selberg-square-sum-25-reflection-integral-edge-transform.md) illustrates how an endpoint order reversal can be lost by a second-moment read. None of these pairs is asserted to be adjacent in a complete cycle.

Exact BigInt replay:
```javascript
function cd(a,b){if(b<0n)return cd(-a,-b);return a/b+(a%b>0n?1n:0n)}
const fd=(a,b)=>-cd(-a,b);
function solve(d){
 let A=[{w:"",p:1n,c:0n,s:1n,l:[[1n,0n,1n]]}];
 for(let i=0;i<d;i++)A=A.flatMap(w=>[1,2].map(a=>{const t=1n<<BigInt(a),p=t*w.p,c=t*w.c+w.s,s=3n*w.s;return {w:w.w+a,p,c,s,l:[...w.l,[p,c,s]]}}));
 const L=64n*3n**BigInt(d);
 for(const w of A){let x=43n;while((w.p*x-w.c)%w.s)x+=64n;w.x=x;}
 let best=null;
 for(const a of A)for(const b of A){
  let D=(b.x-a.x+L)%L;if(!D)D=L;if(best&&D>best[0])continue;
  const x=a.x,sites=[...a.l.map(([p,c,s])=>[p*L/s,(p*x-c)/s]),...b.l.map(([p,c,s])=>[p*L/s,(p*(x+D)-c)/s])];
  let lo=0n,hi=null;
  const lows=[[0n,4n],...sites.map(([k,c])=>[k/2n,(c+1n)/2n])];
  const ups=[...sites.map(([k,c])=>[k,c,1n]),[9n*L,9n*x+5n,16n]];
  for(const [l,j] of lows)for(const [u,v,s] of ups){const aa=u-s*l,bb=s*j-v;if(!aa){if(bb>0n)hi=-1n;}else if(aa>0n){const t=cd(bb,aa);if(t>lo)lo=t;}else{const t=fd(bb,aa);if(hi===null||t<hi)hi=t;}}
  if(hi!==null&&lo>hi)continue;
  const m=lows.reduce((v,[j,k])=>v>j*lo+k?v:j*lo+k,0n);
  if(!best||D<best[0]||(D===best[0]&&m<best[1]))best=[D,m,x+L*lo,a.w,b.w];
 }
 return best;
}
for(let d=1;d<=8;d++) console.log(d,solve(d).map(String).join(' '));
```
