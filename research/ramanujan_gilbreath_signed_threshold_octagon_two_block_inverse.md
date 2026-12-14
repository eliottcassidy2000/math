# Signed two-prefix wheel bounds: a two-block exact inverse

[Euclid's threshold lift](https://github.com/eliottcassidy2000/math/blob/12ad8b521aa335e99dcf877d963a5486ee43fa7a/research/gilbreath_unknown_wheel_phases_threshold_lift_overlapping_spans_20261214.md) handles arbitrary crossing difference constraints, and one arbitrary lower margin. Here the input may have arbitrarily many additional exact or two-sided marked bounds, provided each uses at most **two prefix heights with coefficients ±1**. This includes a signed sum of two prefix heights, not just their difference. There is a magnitude-independent inverse with unknown wheel phases: for each shared omitted class, only the first two integer radius blocks after solving the relaxed LP need to be tested. It does not subsume the one-arbitrary-score optimization or any arbitrary three-read bank.

## Reflect one threshold row

For integer z, put Hᵣ(z)=floor((z−r)/W). Extend by Hᵣ₊wW=Hᵣ−w. Write t=1−W−r. Then
`Hᵣ(−z)=−H_(t mod W)(z)+floor(t/W)`.
A signed pair bound a z_i+b z_j≤c is a difference bound a z_i−(−b z_j)≤c. Apply the ordinary W-threshold difference lift, and replace reflected thresholds by the identity. The result consists entirely of integer octagonal inequalities, that is, rows ±X±Y≤integer (with single variables and possible duplicates). Keep the ordinary monotone row, unit total drop, and fixed wheel forbidden-drop equations. Integral solutions still decode to exactly the original wheel-legal heights. At top radius k=Wq+W−1, each radius edge has RHS constant+q, while all other rows are fixed. This lift imposes a single common omitted class across the tape.

## Integer feasibility from one half-integral vertex

For fixed integer q the LP is bounded when prefix zero is anchored and each adjacent gap has an edit box. Each vertex is half-integral: the tight equalities in each connected component express every variable as a signed root value plus an integer; full rank must fix the root by a unary equation or a sign-reversing closed path, so twice the root is integral. At a vertex x keep its integers fixed and allow each half-integer to round up or down. Feasibility within that cell is 2-SAT: each row forbids at most four assignments to its at-most-two rounding bits.

This cell test is complete. Given any integral feasible y, round each fractional x-coordinate toward the corresponding y-coordinate. A row with one half-integral occurrence has at least half a unit of slack. A row with two has an integer left side; non-tight rows absorb the at-most-one unit increase. A tight row can only fail if both terms (including duplicate occurrences) increase by half a unit. But then both terms also increase from x to y, contradicting feasibility of y. Thus there is a legal rounding in this cell whenever the full system has an integer solution. The argument covers a repeated coordinate of coefficient ±2 as well.

## First radius

Minimize real q≥0 in the lifted LP. If there is no real solution, discard the omitted class. Otherwise let b be the ceiling of the real optimum and choose a half-integral vertex at q=b. If an integral solution y exists at **any** integer block, round this vertex toward y. The preceding argument preserves every hard row independent of the radius since y satisfies it. A radius row need not be tight at y, but its left side can increase by at most one from x, and its right side increases by exactly one at block b+1. Thus an integral solution exists by b+1 whenever it exists at all. Test b and b+1 by the cell method; if both fail, discard the class permanently. Refine within the winning block by monotonicity and O(log W) fixed-radius queries. All LP constraint coefficients are bounded and there are O(nW) variables and O(W) rows per signed bound; the procedure has no scan or binary search over numerical gap or radius magnitudes. This is a wheel-admissibility statement, not a prime-realization or Gilbreath proof.

The [two-mark staircase](https://github.com/eliottcassidy2000/math/blob/782f570c47468d9bc99095b14870e6007a7510ba/research/heraclitus_gilbreath_two_mark_staircase_wheel_inverse_20261214.md) handles a different kind of locality: a few global comparisons on disjoint spans. Here it is the **number of prefix potentials per row**, rather than span overlap or the number of rows, that allows complete rounding. In particular, three selected drivers in a sparse clause can already involve more than two prefix potentials and are not in this class.

The executable checks below compare 232,500 reflected lift tests with signed integer inequalities and audit the hard-row rounding and unit radius loss on 210,000 half-integral row comparisons. These are arithmetic replays of the two proof steps, not a separate implementation of the LP solver.

```js

const md=(a,W)=>(a%W+W)%W;
const H=(x,r,W)=>Math.floor((x-r)/W);
function signedH(x,s,r,W){
 if(s===1)return H(x,r,W);
 const t=1-W-r;return -H(x,md(t,W),W)+Math.floor(t/W);
}
let checks=0;
for(let W of [3,5,15])for(let x=-12;x<=12;x++)for(let y=-12;y<=12;y++)
 for(let a of [-1,1])for(let b of [-1,1])for(let c=-15;c<=15;c++){
  const got=Array.from({length:W},(_,r)=>signedH(x,a,r,W)<=signedH(y,-b,md(r-c,W),W)-Math.floor((r-c)/W)).every(Boolean);
  if(got!==(a*x+b*y<=c))throw Error("lift");checks++;
 }
let seed=610;const R=m=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>6)%m;
let directions=0;
for(let t=0;t<3500;t++){
 let n=5,x=Array.from({length:n},()=>((R(17)-8)/2)),y=Array.from({length:n},()=>R(13)-6);
 let h=x.map((v,i)=>Math.floor(v)===v?v:(y[i]>v?Math.ceil(v):Math.floor(v)));
 for(let k=0;k<60;k++){
  const i=R(n),j=R(n),a=R(2)?1:-1,b=R(2)?1:-1;
  const ev=z=>a*z[i]+b*z[j],c=Math.ceil(ev(x)),hard=Math.max(c,ev(y));
  if(ev(h)>hard||ev(h)>c+1)throw Error("rounding");directions++;
 }
}
console.log({checks,directions});

```
