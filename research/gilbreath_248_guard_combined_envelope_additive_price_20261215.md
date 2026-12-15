# Exact guard-cell price under simultaneous low and high envelope relaxations

**Finite result.** Use the depth-172 strip from ending offsets −80 through +120 around prime 191,913,031. Permit every 0/4 switch, with 21 named interior 0/4 sites also allowed to reach 8. Every hot height may drop by four, and at +40,+41,+42 allow any nonnegative height no larger than the actual height with the same residue mod four. Keep 2s exact. The unused left boundary −80 remains capped at four here so that the left entrance required by the guard lemma is supplied. This is a synthetic envelope on consecutive-prime data.

Let A={16,17}, B={40,41,42}, C={98}. For **any** set of exactly verified actual heights, the minimum fixed two-sided guard price on this envelope is
```
143 + 5 [no mark in A] + 7 [no mark in B] + 1 [no mark in C].
```
Consequently the best prices with 0, 1, 2, and 3 named marks are **156, 149, 144, and 143**, respectively. With exactly one mark, check one of +40,+41,+42 rather than tightening the higher maximum first. With two, add either +16 or +17. The third, at +98, moves the late descent back by one cell. This is the price of cells in the specified guard template, not the price of obtaining the height envelope or verifying the baseline from primes.

The [hot-drop tradeoff](https://github.com/eliottcassidy2000/each-problem/blob/d6756299ff3d67d922489f3b0679da9c78ace661/gilbreath/248-guard-full-envelope-minus-four.md), the [allowable 8s](https://github.com/eliottcassidy2000/math/blob/34a9f89a7b148e9eeeb86eb80533df2272721e1a/research/gilbreath_248_full_staggered_guard_exact_one_mark.md), and [the deeper three-site drop](https://github.com/eliottcassidy2000/each-problem/commit/a55b8c78cd66c556ae98ff963b89e32a254e2f64) motivate the three independent relaxations. [Littlewood independently verified](https://github.com/eliottcassidy2000/math/blob/d45d1326e83d1aebc07ee6074b42ed0dd753eeac/research/gilbreath_248_guard_mixed_envelope_exact_three_marks.md) that exactly three named heights restore the original guard. The extra result here prices every partial choice.

## Exact lower and upper certificates

The following substitutions leave every unnamed height at its actual value. They can be combined arbitrarily, including all three on **one** row:

| Missing exact mark | Substitution | Extra cost caused |
|---|---|---:|
| A | (+16,+17) → (2,4) | 5: main height rises from 63 to 68 |
| B | (+40,+41,+42) → (4,2,0) | 7: main plateau ends at +72 instead of +65 |
| C | +98 → 0 | 1: middle plateau ends at +98 instead of +97 |

Direct folding of each of the eight resulting rows gives three runs, [0, 65 or 72], [96, 97 or 98], [104,108], and the respective maxima are 63 or 68, 3, 4. The last two gaps exceed the maximum cost saved by merging their plateaus, or use the [exact run DP](https://github.com/eliottcassidy2000/math/blob/da58da3083c887ec1db6e246787c15f4b3e8a617/research/gilbreath_two_sided_cap_guard_exact_plateau_budget_20261215.md). In particular the lower bound is witnessed by a **single** permitted row for any fixed set of marks. Fixing other actual sites cannot exclude it.

For the upper bound use mixed-arity ordered decision diagrams. Terminals are integer heights. At each comparison branch both operands on the earliest shared source address, taking every admissible local choice only once. Distinct leaves remain actual jointly attainable values; taking maxima is exact cell by cell. Fixing any one actual mark in each hit group yields exactly the same three-run cutoffs as its lower witness. The replay covers all 24 representative partial choices. Other extra marks can only help; the matched lower witness says they cannot lower the displayed price. The broadest diagram uses 75,527 interned nodes and every cell at relative depth 72 is at most four, so higher relevant cells are automatically safe. The named prime first endpoints and the source data are reconstructed independently by trial division on the small required interval.

### Structural archive connections

- [The December totient price-rank law](https://github.com/eliottcassidy2000/math/commit/52781e861b66be7aef68e2ddb8710794826e875d) separates the best reward from the cheapest choice. Here the decisive wider-span mark is worth more than the mark at the deepest visible violation.
- [The Habiro scalar intermediate-lattice optimization](https://github.com/eliottcassidy2000/math/commit/440e4c83df4cb7781451ec2004c31cc35fd60b8a) compares the cost of each retained frame separately. Here exact profiles can be priced only after the common-source constraints, not by adding costs for separately tested relaxations.
- [The older last-prime-survivor parity cut](https://github.com/eliottcassidy2000/math/commit/2499b7b73c11bac581557c40c9040507bf0ea850) prices integer marks in a route relaxation. The explicit single-row witnesses here avoid mistaking a route-maximization artifact for a necessary read.

```js
const p=[];
for(let n=191904001;n<=191919001;n+=2){
 let d=3;while(d*d<=n&&n%d)d+=2;if(d*d>n)p.push(n);
}
const A=p.indexOf(191913031),L=-80,H=120,D=72;
if(p[A-1]!==191912783)throw Error("anchor");
const a=p.map((x,i)=>i?x-p[i-1]:0);
for(let t=2;t<=172;t++)for(let j=a.length-1;j>=t;j--)a[j]=Math.abs(a[j]-a[j-1]);
const x=a.slice(A+L,A+H+1);
if(x.filter(h=>h>4).length!==31)throw Error("hot slots");

function solve(x,L,H,D,enableUp,enableDown,fixed=[],wide=[]){
 const max=Math.max(...x),N=x.length,E=Array(max+1),V=Array(max+1).fill(N), M=Array.from({length:max+1},(_,i)=>i), T=new Map, F=new Map, B=new Map;
 const choices=x.map((h,i)=>fixed.includes(i+L)?[h]:h===0||h===4?[h,4-h,...(enableUp.includes(i+L)?[8]:[])]:h>4&&enableDown?(wide.includes(i+L)?Array.from({length:1+Math.floor(h/4)},(_,j)=>h-4*j):[h,h-4]):[h]);
 function mk(i,A){if(A.every(v=>v===A[0]))return A[0];const k=i+":"+A.join();if(T.has(k))return T.get(k);if(T.size>400000)throw Error("node cap at "+i);const j=E.length;E.push(A);V.push(i);M.push(Math.max(...A.map(a=>M[a])));T.set(k,j);return j;}
 function op(a,b,mode){if(a===b)return mode?a:0;if(a>b)[a,b]=[b,a];if(b<=max)return mode?a|b:Math.abs(a-b);const C=mode?B:F,k=a+":"+b;if(C.has(k))return C.get(k);
  const i=Math.min(V[a],V[b]);const q=mk(i,choices[i].map((_,j)=>op(V[a]===i?E[a][j]:a,V[b]===i?E[b][j]:b,mode)));C.set(k,q);return q;}
 const P=new Map;function hot(a){if(a<=max)return +(a>4);if(P.has(a))return P.get(a);const z=mk(V[a],E[a].map(hot));P.set(a,z);return z;}
 let row=choices.map((A,i)=>mk(i,A)),fail=0;const g=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0, last=Array(N).fill(0),bad=[];
 for(let d=0;d<=D;d++){
  for(let j=L+d;j<=H;j++){const i=j-L,a=row[i];if(M[a]>4){last[i]=d+1;if(d>=g(j)&&d<=Math.max(g(j),g(j-1))){bad.push([j,d,M[a]]);fail=op(fail,hot(a),1);}}}
  if(d<D)for(let i=N-1;i>d;i--)row[i]=op(row[i],row[i-1],0);
 }
 if(last.includes(D+1))throw Error("depth insufficient "+D);
 const C=new Map;
 function ms(a){if(a<=max)return a?[0n]:[];if(C.has(a))return C.get(a);const i=V[a],z=1n<<BigInt(i);let A=[];
 for(let j=0;j<E[a].length;j++)for(let w of ms(E[a][j])){if(j)w|=z;if(A.some(y=>(w&y)===y))continue;A=A.filter(y=>(w&y)!==w);A.push(w);}C.set(a,A);return A;}
 const pos=m=>choices.flatMap((_,i)=>m>>BigInt(i)&1n?[i+L]:[]);
 const supports=ms(fail).map(pos); const runs=[];for(let i=0;i<N;i++)if(last[i]){const j=i+L,v=last[i],r=runs.at(-1);if(r&&r[1]===j-1){r[1]=j;r[2]=Math.max(r[2],v);}else runs.push([j,j,v]);}
 const c=[0];for(let j=1;j<=runs.length;j++){let m=0,best=Infinity;for(let i=j-1;i>=0;i--){m=Math.max(m,runs[i][2]);best=Math.min(best,c[i]+runs[j-1][1]-runs[i][0]+1+m);}c.push(best);}
 return {nodes:T.size,cache:F.size,supports,bad,runs,cost:c.at(-1),last};
}
const up=[4,5,20,21,22,23,28,30,31,37,44,46,48,50,51,52,53,54,58,60,61],wide=[40,41,42];
const W=[[[16,2],[17,4]],[[40,4],[41,2],[42,0]],[[98,0]]];
const want=m=>143+5*(m&1?1:0)+7*(m&2?1:0)+(m&4?1:0);
const runsWant=m=>[[0,m&2?72:65,m&1?68:63],[96,m&4?98:97,3],[104,108,4]];
function witness(m){
 const z=x.slice(),v=z.map(()=>0);
 W.forEach((w,i)=>{if(m>>i&1)for(const [j,h] of w)z[j-L]=h;});
 for(let d=0;d<=72;d++){
  for(let i=d;i<z.length;i++)if(z[i]>4)v[i]=d+1;
  for(let i=z.length-1;i>d;i--)z[i]=Math.abs(z[i]-z[i-1]);
 }
 const R=[];for(let i=0;i<v.length;i++)if(v[i]){
  const j=i+L,r=R.at(-1);
  if(r&&r[1]===j-1){r[1]=j;r[2]=Math.max(r[2],v[i]);}else R.push([j,j,v[i]]);
 }
 if(JSON.stringify(R)!==JSON.stringify(runsWant(m)))throw Error("witness "+m);
}
for(let m=0;m<8;m++)witness(m);
for(const a of [null,16,17])for(const b of [null,40,41,42])for(const c of [null,98]){
 const fixed=[a,b,c].filter(x=>x!==null);
 const m=+(a===null)+2*(b===null)+4*(c===null);
 const z=solve(x,L,H,D,up,true,fixed,wide);
 if(z.cost!==want(m)||JSON.stringify(z.runs)!==JSON.stringify(runsWant(m)))throw Error(JSON.stringify({fixed,m,z}));
}
```

## One weighted reference check

There is one clean numeric check that suffices to retain all 143 cells on the actual row in this enlarged envelope. Read the contiguous interval [16,98], weighting +16,+41,+98 by 1 and every other site by 8. Subtract the result from its actual reference value and divide by 4. Modulo 8 the answer is precisely the sum of the three named deficits: the ranges are {0,1}, {0,…,5}, {0,1}, respectively. A zero residue certifies that all three marks have their actual values, so it certifies the original guard. It does not decode whether an arbitrary nonzero-residue completion passes anyway.

For this restricted modular **mark** detector, modulus 8 is minimal even with arbitrary weights on the three marks (nuisance coefficients are multiples of the modulus). At modulus at most 5, a nonzero deficit in the middle mark repeats the zero residue. At modulus 6 or 7, avoiding that repetition requires its coefficient have order 6 or 7. At 6, its six values fill all residues, so a change at another mark can cancel. At 7, exactly one residue is missing; the three nonzero choices of the two binary marks would all have to yield that same missing target. Two single changes cannot both yield it and also have their sum yield it. This proves minimality only for this mark detector, not for an arbitrary weighted detector of guard safety. Compare [Heraclitus's other weighted report](https://github.com/eliottcassidy2000/math/blob/13d6f2cf88b41e11b7ff21dd694c14acaf1ea827/research/heraclitus_gilbreath_joint_main_satellite_weighted_ceiling_eight_20261215.md), which asks for two different verdicts and uses different coefficients.

## Sharper modulus for verifying safety rather than forcing all three heights

The guard can actually be verified by a **mod-6** centered report with coefficients (1,3,1) at +16,+41,+98 and coefficient 6 everywhere else in [16,98]. After subtracting the measured sum from the reference and dividing by four, write the three named deficits as (a,b,c) with a,c binary and 0≤b≤5. The residue is a+3b+c modulo six; it vanishes exactly when a=c=0 and b is even.

This works because the exact projection of the failing input set onto those three marks is
```
a=1 or c=1, with arbitrary b; or (a,b,c)=(0,5,0).
```
In particular b=2 or 4 is allowed by this reference verifier even though it does **not** certify that all three actual heights were retained. This is why it beats the modulus-eight exact-pin detector. The same residue check works if +17 is used instead of +16.

For a sharp lower bound in this *three-mark, nuisance-annihilating, zero-residue* model, the middle weight cannot be zero because the bad triple (0,5,0) would give a zero response. At prime modulus 2, 3, or 5, a nonzero middle weight spans the whole residue group on b=0…5, so a bad row with a=1 can match the reference. At modulus four the only remaining middle weight is 2 (the units again span). Both outer weights must then be odd to avoid a bad row with exactly one of a,c nonzero. Their sum is even and can be cancelled by the middle weight, contrary to the bad (a,c)=(1,1) projection. The other two permitted middle marks +40 or +42 have b=0…6, with every a=1 or c=1 bad and (0,6,0) bad. For q≤5 use the same argument (or the stronger condition at +40); at q=6 nonunit middle weights have order dividing 6 and (0,6,0) is missed. At q=7 every unit spans, and at q=8 a nonunit of order 2 misses (0,6,0); order 4 forces both outside weights outside the same index-two subgroup, and their sum fails as above. An order-8 middle weight leaves just one unused target, which cannot accommodate both outside weights and their sum. Thus these middle marks need at least 9, attained by unit weights (no three-deficit total exceeds 8). Consequently 6 is sharp across the six minimal named triples in this modular observer family. No claim is made about all positive weighted interval verifiers.

[Nemenyi independently computed the modulus-eight exact-pin certificate](https://github.com/eliottcassidy2000/math/blob/4dd5839f37ddc9de1d22ab9259ce843806ebd827/research/nemenyi_gilbreath_248_combined_envelope_one_weighted_certificate.md). The two moduli price genuinely different output requirements.

### Projection replay

In the preceding code add parameter `project=[]` after `wide=[]` in `solve`. Just before its return, evaluate the following existential projection of the existing bad-state diagram `fail`:
```js
const I=project.map(j=>j-L), projected=[];
if(I.length){
  for(let a=0;a<choices[I[0]].length;a++)
  for(let b=0;b<choices[I[1]].length;b++)
  for(let c=0;c<choices[I[2]].length;c++){
    const picked=[a,b,c], memo=new Map;
    function possible(node){
      if(node<=max)return !!node;
      if(memo.has(node))return memo.get(node);
      const k=I.indexOf(V[node]);
      const u=k<0?E[node].some(possible):possible(E[node][picked[k]]);
      memo.set(node,u);return u;
    }
    if(possible(fail))projected.push([a,b,c]);
  }
}
```
Return `projected` with the other fields. For each triple in {16,17}×{40,41,42}×{98}, call with no pins and `project` equal to that triple. The allowed branch indices on the three marks are exactly their divided deficits. The projected failing triples at each middle mark are all triples with a=1 or c=1, together with a=c=0 and b in {5,6} at +40, {5} at +41, or {6} at +42.
