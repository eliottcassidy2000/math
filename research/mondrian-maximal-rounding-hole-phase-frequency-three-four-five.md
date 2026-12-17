# The full CRT frequency of maximal rounding holes at three, four and five marks

In the [fixed-gap rounding family](https://github.com/eliottcassidy2000/math/blob/7cc7a78a9d6af8e8751c76f2c014d6b02b91961e/research/ramanujan-mondrian-two-prime-four-hole-crt-frequency.md), condition on the weak shorter-side phases, fix m distinct marked primes and vary the prescribed gap over a full finer CRT fiber. Assume the primes exceed 2m−1 and are outside the axis and tile-area support. Let P be their product. Count runs of exactly 2m deleted weak positions in a fine period.

**Three marks:** there are exactly **12/P** gap families with one such run, **24/P** with two, and **2/P** with six, with none of the other positive counts. The probability of no maximal run is **1−38/P**. The mean is 72/P. A family cannot support both starting signs even though both appear in the distribution.

The following row entries list (number of runs : number of phase classes); divide the second numbers by P for probabilities, and allocate the remaining probability to zero.

| Marks | Positive run-count frequencies (unnormalized) |
|---:|---|
| 3 | 1:12, 2:24, 6:2 |
| 4 | 1:48, 2:216, 4:96, 6:40, 24:2 |
| 5 | 1:240, 2:1920, 4:2340, 6:600, 8:540, 12:420, 18:40, 24:60, 120:2 |

The table counts fixed-gap families, not the number of aspect winners. Particular witnesses can land on rare classes; see the [six-hole fixed-gap example](https://github.com/eliottcassidy2000/math/blob/11dd002c11b827d222ccc05a92556c502342f4f2/research/mondrian-three-prime-six-consecutive-rounding-holes.md).

## Proof

On each sign the m holes have distinct prime ownership: every one of the m primes contributes exactly once since none can strike twice in m consecutive indices. Represent the ownership offsets on the two signs by permutations a and b of 0,…,m−1 indexed by prime label. Their required phase-difference vector is a−b for one starting sign and a−b−1 for the other (up to the convention for which difference is taken). Every compatible pair fixes the actual start index uniquely by CRT. Distinct pairs giving the same difference vector still give distinct runs, since any one run uniquely determines its ownership.

Every coordinate of these integer vectors lies in [−m,m−1]. Reduction modulo the marked primes is injective on that entire coordinate range. Also the two collections are disjoint before reduction, since their coordinate sums are 0 and −m. Therefore the multiplicity histogram is *twice* the histogram of differences of two permutations, with no modular aliasing. The exact CRT variation of the prescribed gap makes each phase vector equally frequent: increasing the gap by the coarse period shifts the deleted index on the sign where the marked axis is larger by one, leaving the other sign fixed. The phase at each prime shifts by a unit ±1.

For m=3, the zero vector has multiplicity 6. The six permutations of (−2,0,2) each have multiplicity 1, by exchanging the extreme offsets. The six permutations of (−1,0,1) each have multiplicity 2, by exchanging adjacent offsets. The two cyclic-shift types (−2,1,1) and (2,−1,−1) each have three permutations with multiplicity 2. Doubling accounts for the other starting sign. This also explains why there is no phase with three, four or five runs at three marks.

## Exact replay at m=3,4,5

```js
function permutations(n){
  const out=[];
  function go(a){
    if(a.length===n){out.push(a);return;}
    for(let i=0;i<n;i++)if(!a.includes(i))go([...a,i]);
  }
  go([]);return out;
}
function hist(n){
  const p=permutations(n),D=new Map(),H={};
  for(const a of p)for(const b of p){
    const key=a.map((x,i)=>x-b[i]).join();
    D.set(key,(D.get(key)||0)+1);
  }
  for(const v of D.values())H[v]=(H[v]||0)+2;
  return JSON.stringify(H);
}
if(hist(3)!=='{"1":12,"2":24,"6":2}' ||
   hist(4)!=='{"1":48,"2":216,"4":96,"6":40,"24":2}' ||
   hist(5)!=='{"1":240,"2":1920,"4":2340,"6":600,"8":540,"12":420,"18":40,"24":60,"120":2}')
  throw Error("phase histogram");
```
