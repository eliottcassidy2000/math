# The cap-42 wheel rejects both stock base-four switches but keeps two other rectangles

[Gauss's live test](https://app.slack.com/archives/C0CR5PHT4LR/p1797571559983939) asks which Prouhet moves survive after fixing the low chunk and all shifted histograms. [Euler's exact moment census](https://github.com/eliottcassidy2000/math/blob/f62f0aaca7678a3f4e47969adf6177bb673416f2/research/gilbreath-six-chunk-prouhet-switch-exact-moment-census.md) isolates the one six-site second-moment alias. Here is a separate **first-moment switch classification** and a local reason the two stock templates split the wheel.

For the sixteen cap-42 marked shifts the allowed start residues modulo 3,5,7,13 are respectively {2},{4},{1},{2,7,9}. A switch of two base-four colors x,y across four distinct positions that keeps each color's count and positional sum has, up to orientation, jump
```
Δ=(y−x)4^j(1−4^a)(1−4^b),    0<a<b.
```
Indeed the two pairs of positions have equal sums, so the endpoints in sorted order must be paired against the two interior positions. With four positions and exact first moments per color, no more than two colors can change: a color moved only once must leave and enter at the same site. A fixed low chunk places the four changed positions above it.

## Exact local gate

The order of 4 is 2 mod 5 and 3 mod 7. Since 0<|y−x|≤3, the two starts can both pass the singleton wheel gates at 5 and 7 **iff** at least one step is even and at least one step is divisible by three, conditional on the first start passing. The 3-gate is preserved automatically. At 13 the order is six: a step divisible by six preserves the residue for every starting word. Otherwise the second 13-test is the literal translation in {2,7,9}; for any nonzero translation at most one of these starting residues can pass, because all six ordered nonzero differences are distinct.

Consequences:
- The stock dyadic first-moment switch (steps 1,2) always breaks the 7-gate if one end passes it. The stock odd-step switch (1,3) always breaks the 5-gate. So neither can link two wheel survivors, independent of the 576-word profile. A composition with exactly one of each stock switch also fails, since only the odd step acts at 5 and only the dyadic step acts at 7.
- The smallest possible step sum for a four-site switch through the singleton gates is 5 (steps 2,3). The smallest sum that universally preserves the whole wheel, including the 13-gate, is 7 (steps 1,6). In the latter statement “universally” means all three allowed residues at 13, not just one start.

## Exact named pairs

Both short non-stock rectangles are physically present among the 62 wheel survivors, with all 32 shifted histograms intact:
```
31141365179 → 31272969659 : base-four sites 6,9,10,13 (steps 3,4)
32080659899 → 32111625659 : base-four sites 7,9,10,12 (steps 2,3)
```
Both trade the colors 0 and 2 and keep the two low chunks unchanged. The third colored-first-moment alias uses eight changed sites and colors 0,1,3; it is not one four-site rectangle. Colored base-eight first moments still distinguish the whole 576-word profile, so these are explicitly base-four moment statements, not simultaneous colored moment equalities in both radices.

Across the full 576-word profile there are exactly twenty base-four stock odd-step moves with fixed low chunk and matching all shifted histograms, all on suffix 1467; the stock dyadic bank has none. They occur ten times with each color pair {0,1} and {0,2}. Four odd-step edges have a wheel survivor at one end, and none at both ends. This is consistent with the local gate and yields concrete near-misses:
```
63386441147 ↔ 63485531579
63435212219 ↔ 63436760507
65534002619 ↔ 65633093051
65901462971 ↔ 65903011259
```
The failed endpoints in the first two rows have the same marked wheel defects (prime 5 at shifts 68,228 and prime 13 at shift 270); those in the last two also match each other (prime 5 at 54,144,194,294; prime 13 at 150,228). These are local switch tests, not actual consecutive-prime starts.

## Replay

Use the [full profile replay](https://github.com/eliottcassidy2000/math/blob/b1874f75f2f459c6e23a481f475b0fdfa5c12b49/research/riemann-gilbreath-six-chunk-full-profile-prime-veto.md), collecting each n at the line containing `total++` into an array full. The array eligible is already the list of 62. Here is the short exact base-four scan:
```js
const FF=new Set(full), EE=new Set(eligible);
const digs=n=>{let a=[];for(;n;n=Math.floor(n/4))a.push(n%4);return a;};
function probe(A,a,b){
 const S=new Set(A);let out=[];
 for(const n of A){const u=digs(n);for(let j=3;j+a+b<18;j++){
  const x=u[j]||0,y=u[j+a]||0;
  if(x===y||(u[j+b]||0)!==y||(u[j+a+b]||0)!==x)continue;
  const m=n+(y-x)*4**j*(1-4**a)*(1-4**b);
  if(m>n&&S.has(m))out.push([n,m,j,x,y]);
 }}
 return out;
}
const O=probe(full,1,3),D=probe(full,1,2);
if(O.length!==20||D.length||O.filter(x=>x[3]+x[4]===1).length!==10||
 O.some(([n,m])=>n%4096!==1467||m%4096!==1467)||
 O.filter(([n,m])=>EE.has(n)||EE.has(m)).length!==4||
 O.some(([n,m])=>EE.has(n)&&EE.has(m)))throw Error('stock switches');
const W=[];for(let a=1;a<15;a++)for(let b=a+1;a+b<15;b++)W.push(...probe(eligible,a,b));
if(JSON.stringify(W.map(r=>r.slice(0,2)))!=='[[32080659899,32111625659],[31141365179,31272969659]]')throw Error('compatible rectangles');
```
