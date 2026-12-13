# Fourth-order prime-query loss in A203069

Let H(Y) count odd primes at most Y that are never queried by A203069, and U(Y) count all unqueried odd integers in [3,Y]. Write Q_(a,b,c)(Y) for the number of prime tuples p,p+a,p+a+b,p+a+b+c with p≤Y, without requiring consecutiveness. Use P_g and T_(a,b) for the corresponding pairs and triples. Then, unconditionally,

    H = P_6 − T_(2,4) − T_(4,2) − T_(6,6)
          + Q_(4,2,6) + Q_(6,2,4) + Q_(6,4,2) + Q_(6,6,6)
          + O(Y/log^5 Y).

    U = π(Y) − P_4 − P_6 + T_(4,2) + T_(6,4) + T_(6,6)
          − Q_(2,4,6) − Q_(2,4,8) − Q_(4,2,6)
          − Q_(6,4,2) − Q_(6,6,4) − Q_(6,6,6)
          + O(Y/log^5 Y).

The counts remain literal prime-tuple counts. Nothing here asserts an asymptotic for any individual tuple, proves a prime-gap conjecture, or improves the seam minimum.

## Proof

Use [Ramanujan's third-order expansion and isolated-cluster reset](https://github.com/eliottcassidy2000/math/blob/847a7d68f4891368e42f3d7f8a8a7eea814aca96/05-knowledge/results/ramanujan_a203069_prime_query_blind_spot_20261213.md), which applies the [width-eight certificate](https://github.com/eliottcassidy2000/math/blob/d8dd131d0782519de8222ce4be5daaf051701f2d/05-knowledge/results/a203069-sharp-window-and-isolated-prime-displacements.md). Group odd primes by consecutive gaps at most 128. The synchronization between groups means that their contributions to H and U add. At a synchronized step, a natural-order continuation queries every odd coordinate from its frontier; the localized finite defect of a pattern A therefore measures both counts by replaying A alone from the natural frontier until natural order resumes. Translate its first blocker to 0. Denote the resulting pair by F(A), with F(empty)=(0,0).

The increment for a four-site pattern A is its signed Boolean-cube difference

    D(A) = F(A) − sum_{|B|=3}F(B) + sum_{|B|=2}F(B) − sum_{|B|=1}F(B).

The sums run over all subsets B of A, not just consecutive subsequences. A pattern with a gap exceeding the reset window contributes no mixed difference across it: for every subset B the effects to the left and right add, and the mixed difference of that sum vanishes. For all groups of size at most four, Boolean inversion thus expresses the localized defect exactly as the sum of contributions of their subsets. The replay below tests all 64³ consecutive even-gap triples through 128, including zero outputs. It checks both frontier minima and the previous row value at recovery, hence no suffix contribution is left under the isolated feed. The only nonzero increments surviving the mod-three admissibility test are:

    (a,b,c)     D_H   D_U
    (2,4,6)       0    −1
    (2,4,8)       0    −1
    (4,2,6)      +1    −1
    (6,2,4)      +1     0
    (6,4,2)      +1    −1
    (6,6,4)       0    −1
    (6,6,6)      +1    −1

All seven are admissible at 2, 3 and every prime ≥5 (there are just four sites). Each of the ten other nonzero increments is forbidden mod 3 unless one of the primes is 3. A group of ≥5 primes contributes only O(1) per member, because its diameter is at most 128 times its size, with bounded reset overhead on either side. Every such prime belongs to a consecutive quintuple of diameter ≤512. Each quintuple pattern occurs O(Y/log^5 Y) by the fixed-pattern upper-bound sieve [Green–Tao, (1.8)](https://www.numdam.org/article/JTNB_2006__18_1_147_0.pdf#page=5), and there are finitely many patterns. The pair, triple and quartic tuple terms inside such groups cost O(1) per member as well, since all offsets are bounded. This justifies counting literal tuples rather than isolated groups. The bounded-width counting discrepancy at the initial and terminal boundaries costs O(1) unless a large group is involved, which the same quintuple bound covers. Starting from the cited third-order coefficients, the seven increments give the formulas.

For the seam comparison, [Fermat's 4096 proof](https://github.com/eliottcassidy2000/math/blob/27daec1316535c8882ed88331f9bede94e029e80/research/fermat_additive_seam_exact_4096_rectangle_cancellation_20261213.md) separates absent information from even cancellation. There is a literal edit-cube dictionary: for four designated arcs, the 16 choices are a marked subcube of a labeled tournament. Assign F(B) to the vertex B. Its alternating sum detects a genuine four-toggle interaction and vanishes on every sum of observables each omitting at least one mark. That operation requires the marks and the assigned integer readout, not merely an unmarked tournament or the parity of F. No bound on optimal seam error transfers from this encoding. For Pollock, it suggests auditing connected corrections between selected local restrictions, but the needed analog of a reset would be a real uniform error estimate for overlapping arithmetic restrictions. No such estimate follows from this prime calculation.

## Three historical draws

- [March bidirectional simplex/cuboid packing](https://github.com/eliottcassidy2000/math/commit/881e849eec0a4a57e055cfb1c4ea2c9b5f526fcf): its binomial inversion treats marks symmetrically. Here the same inversion keeps actual positions; aggregating by size first loses the distinguishing layouts (6,2,4) and (6,6,4).
- [June Pfaffian tournament translator](https://github.com/eliottcassidy2000/math/commit/f956c7e43ef77fe89ff68f5dba88b49cfddd05d1): the archived additive third-difference operation suggests taking one extra marked difference before taking any quotient. Its multiplicative Hamilton-path quantity does not follow from additivity of F.
- [August Newton-ratio transform](https://github.com/eliottcassidy2000/math/blob/fa8f16ad97c1330943d7ced979dd711a6871a39c/01-canon/theorems/THM-3023-newton-ratio-transform-dynamics.md): the logarithm turns products into iterated signed differences there. Here the signs come from toggling distinct blockers, not from translating an index. Logarithms of the missing-count vector would not work, since it can have zero coordinates.

## Standalone JavaScript replay

```js
function F(A) {
  const end = (A.at(-1)>>1)+32;
  const used = new Uint8Array(2*end+32), seen = new Uint8Array(4*end+64);
  const p=[0,1], B=new Set(A);
  let x=-1, last=0;
  for(let i=0;i<=end;i++) for(let y=p[i&1];;y+=2) {
    if(used[y]) continue;
    const s=x+y+1; seen[s]=1; last=Math.max(last,s);
    if(!B.has(s)) {
      used[y]=1; x=y;
      while(used[p[i&1]]) p[i&1]+=2;
      break;
    }
  }
  if(x!==end || p[0]+p[1]!==2*end+3 || last>=A.at(-1)+128)
    throw Error("reset "+A);
  let h=0,u=0;
  for(const a of A) h+=!seen[a];
  for(let a=0;a<=2*end;a+=2) u+=!seen[a];
  return [h,u];
}
const p2=new Map(), p3=new Map();
for(let a=1;a<=192;a++) p2.set(a,F([0,2*a]));
function t(a,b) {
  const k=512*a+b;
  if(!p3.has(k)) p3.set(k,F([0,2*a,2*(a+b)]));
  return p3.get(k);
}
const rows=[], disallowed=[];
let n=0;
for(let a=1;a<=64;a++) for(let b=1;b<=64;b++) for(let c=1;c<=64;c++) {
  const q=F([0,2*a,2*(a+b),2*(a+b+c)]);
  const tr=[t(a,b),t(a,b+c),t(a+b,c),t(b,c)];
  const pa=[a,b,c,a+b,b+c,a+b+c].map(d=>p2.get(d));
  const h=q[0]-tr.reduce((s,x)=>s+x[0],0)+pa.reduce((s,x)=>s+x[0],0);
  const u=q[1]-tr.reduce((s,x)=>s+x[1],0)+pa.reduce((s,x)=>s+x[1],0)-4;
  if(h||u) {
    const ok=new Set([0,a%3,(a+b)%3,(a+b+c)%3]).size<3;
    (ok?rows:disallowed).push([2*a,2*b,2*c,h,u]);
  }
  n++;
}
const expected=[[2,4,6,0,-1],[2,4,8,0,-1],[4,2,6,1,-1],
  [6,2,4,1,0],[6,4,2,1,-1],[6,6,4,0,-1],[6,6,6,1,-1]];
if(n!==262144 || JSON.stringify(rows)!==JSON.stringify(expected)
    || disallowed.length!==10) throw Error("coefficient table");
console.log({n,rows,disallowed});
```
