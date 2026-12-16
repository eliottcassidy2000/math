# The exact reflected terminal flag survives every prime wheel at height 18

The [exact height-14 join](https://github.com/eliottcassidy2000/math/blob/c1bdbac3fd69c511992b5efd5ceb081cefe51918/research/gilbreath-exact-00100-reflected-sharp-fourteen.md) uses a periodic core that fails modulo 3. The [height-18 core](https://github.com/eliottcassidy2000/math/blob/4ea6c8b5110dc92e6ac44853f75d294fb5796072/research/fermat-gilbreath-period-eight-sharp-fourteen-and-prime-wheel-eighteen.md) already passes every prime wheel on a half-line, but that by itself does not join to the exact terminal word. The six-column moving join can do both: there is a single infinite cap-18 flag-free reverse lift of **(0,0,1,0,0)** with prime-admissible complete rows at every positive depth divisible by eight.

At those depths the full set of doubled prefix offsets, including the right correction strip, is
```
0, 4, 18, 34, 70, 102, 130, 150, 174, 190.
```
It misses respectively residues 1, 2, 1 and 2 modulo 2, 3, 5 and 7. Every prime at least 11 has more residues than the ten offsets. As depth increases, only the run of repeated offset 70 between the bulk and the moving strip grows.

## Consequence for actual primes

Fix any positive depth divisible by eight. Write C_j for its doubled offsets in order (with repetitions) and let j range over the full list. The forms x+2jA+C_j have pairwise nonproportional linear parts. Every local factor is positive: set A=0 modulo the testing prime and choose x avoiding the negatives of the listed offsets. In large positive boxes the [Green–Tao finite-complexity theorem](https://annals.math.princeton.edu/2010/171-3/p08), with the [Green–Tao–Ziegler inverse theorem](https://arxiv.org/abs/1009.3998), gives increasing packets of actual primes with half-gaps equal to this exact finite top row plus the common constant A. The first difference eliminates A, so the exact terminal flag survives. No two marked primes are required to be consecutive.

For clarity, the [conditional consecutive-packet argument](https://github.com/eliottcassidy2000/math/blob/d3aef8642347298e7fa2b15337c7a84cebc7c28c/research/weil-gilbreath-cap-eighteen-consecutive-prime-prefix.md) transfers as well. For a fixed packet length choose a positive A divisible by all primes no larger than the number of marks; then the univariate marked offsets remain admissible. For each skipped integer offset choose a distinct auxiliary prime larger than the total packet span, and force its translate to be divisible by that prime via CRT. None of the marked translates is thereby forced composite. Dickson's conjecture for the marked forms on this CRT progression would make the whole packet consecutive. This is conditional and does not identify such a packet in the sequence starting at 2.

## Explicit lift

For i<4 use the transient rows below. For i≥4 use a prefix of length i−1 of phase i mod 8 of the periodic core. Append a width-six even strip. At depth 7 all three nonzero even bulk columns have entered; thereafter one new bulk zero is inserted at each step, and the right strip runs its autonomous eight-cycle. This is the same moving-boundary mechanism as at cap 14, with a different finite join and cycle.

```js
const h=[[0,0,1],[1,1,1],[5,6,7],[2,7,1],[2,0,7]],p=[[0,0],[1,1,1],[4,3,4,5],[4,8,5,1,6],[4,8,0,5,6,0]];
const H=[[0,2,7],[1,1,3],[5,6,7],[2,7,1],[2,0,7],[1,3,3],[3,4,7],[2,5,1]],V=[[8,10,10,8,8,10,10,8],[0,18,0,18,0,18,0,18],[18,18,18,18,18,18,18,18]];
const join=[[4,8,0,5,6,0],[9,1,1,6,0,0],[9,8,7,1,1,1]];
const cycle=[[0,8,1,2,1,2],[0,8,7,5,6,4],[0,8,1,6,0,4],[0,8,7,1,1,5],[0,8,1,2,1,6],[0,8,7,5,6,0],[0,8,1,6,0,0],[0,8,7,1,1,1]];
function row(i){
 if(i<4)return h[i].concat(p[i].map(x=>2*x));
 const t=i%8,a=H[t].slice();
 for(let j=0;j<i-4;j++)a.push(V[j]?.[t]??0);
 return a.concat((i<7?join[i-4]:cycle[(i-7)%8]).map(x=>2*x));
}
function step(a,b){
 if(b.length!==a.length+1||b.some(x=>x<0||x>18))throw Error("cap/length");
 for(let j=0;j<a.length;j++){
  const z=b[j+1]-b[j];
  if(Math.abs(z)!==a[j]||(z<0&&(z&1)))throw Error("difference");
 }
}
for(let j=1;j<=15;j++)step(row(j-1),row(j));
for(let t=0;t<8;t++){
 const bulk=t=>H[t].concat(V.map(v=>v[t]),[0,0]);
 step(bulk(t).slice(0,-1),bulk((t+1)%8));
 step(cycle[t].map(x=>2*x),[0,...cycle[(t+1)%8].map(x=>2*x)]);
}
let offsets=[0];for(const x of row(8))offsets.push(offsets.at(-1)+2*x);
offsets=[...new Set(offsets)];
if(offsets.join()!=="0,4,18,34,70,102,130,150,174,190"||
 [2,3,5,7].some(p=>new Set(offsets.map(x=>x%p)).size===p))throw Error("wheel");
```

The periodic bulk and the autonomous strip give the identities for every depth; the finite checks cover their join and the start. The admissibility result concerns the chosen depths, not every phase and not all cap-18 lifts. It makes no claim of optimal height among aperiodic prime-admissible lifts. Neither the absolute-difference conjecture for the original prime sequence nor an unconditional consecutive-prime obstruction follows.
