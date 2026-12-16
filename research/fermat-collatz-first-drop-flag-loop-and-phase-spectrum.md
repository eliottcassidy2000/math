# A marked Collatz flag loop is born at first descent, and dies at the first return above the mark

This extends the [horned-sphere tournament interface](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/fermat_alexander_horned_sphere_tournament_interface_20261213.md) and the [reachability/flag-complex separation](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/alexander-horned-sphere-tournament-cut-blind-loop.md). Alexander's [original example](https://doi.org/10.1073/pnas.10.1.8) motivates retaining complementary loop data; the finite complex below is not a horned sphere. We use the shortcut map T: n ↦ n/2 if even, (3n+1)/2 if odd.

## 1. The tournament barcode is exact for any hit tape

For a seed n and horizon h, set hit j ⇔ T^j(n)<n. Make the chronological tournament on r,s,1,…,h in that order, where r is the root and s is a sentinel. Reverse only r→j at hits. Let X_h be its simplicial complex of transitive subtournaments, and define b to be the first hit and d the first **nonhit after b**, with missing times ∞. Use inclusion of prefixes as h grows.

* If h<b, the tournament is transitive and X_h is a simplex.
* If b≤h<d, the link of r is the disjoint union of two nonempty simplices. X_h is homotopy equivalent to S¹.
* If d≤h, the root link is contractible and so is X_h.

Proof: the nonroot vertices form a simplex. The root-link shores are A (nonhits, including s), and B (hits). A mixed simplex at the root is legal exactly if each chosen hit precedes every chosen nonhit (the otherwise reversed triple cycles). The common-neighbor complex on A is the single simplex on nonhits later than the first hit b, or the empty realization if there are none. The two-shore link formula yields a suspension of that simplex, or two components in the empty case. For h≥b the whole flag complex is the homotopy pushout of the nonroot simplex and the cone on the link along the link; hence it suspends the link once more. During b≤h<d the two link components remain identifiably A and B, so the inclusion maps are isomorphisms on reduced H_0 of the link. Natural Mayer–Vietoris gives the same on H_1(X_h), and the literal triangle loop (r,s,b) generates throughout. Thus the barcode is the single interval [b,d), not a succession of new loops.

Reachability behaves differently. If j is the latest hit then {r,s,1,…,j} is exactly the strong component of r, since r reaches all vertices via s and everyone up through j reaches r via j. If h is a hit the reachability topology is indiscrete. Even *among such horizons* the flag complex distinguishes whether a nonhit occurred since the first hit: appending a hit after the first miss makes even reachability indiscrete again, but never revives the loop.

## 2. The entire finite birth–death spectrum at infinity

On a fixed parity word the finite-time map is (3^{s_t} n + C_t)/2^t, where s_t counts odd steps and C_t≥0. This is the affine data behind the [Bernstein–Lagarias parity coordinate](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13). On that word and all sufficiently large positive lifts, hit t is therefore equivalent to s_t<c_t, where c_t=ceil(t log_3 2) and c_0=0. An explicit cutoff for simultaneous agreement at a finite horizon is n>max C_t/(2^t−3^{s_t}), over contracting prefixes only. This quantifies the mark that smoothing the dyadic space does not carry.

A birth b is possible iff c_b=c_{b−1}+1. Necessity: at a first downward crossing the last bit is zero and s_b=c_b−1. Sufficiency: use c_b−1 ones then zeros through time b. For that birth a finite death d>b is possible **iff**
```
c_d = c_{d−1},      c_d − c_b + 1 ≤ d − b .
```
Death requires an odd bit, incoming count c_d−1, and enough room for the needed odd steps. Conversely after b use zeros then precisely c_d−c_b+1 ones through d. The final one-step count lands on c_d and the previous count is below c_{d−1}. During the run of ones the excess s_t−c_t is nondecreasing, so all earlier times of the run are below; during the preceding zeros it is nonincreasing. This proves exactness (choose any sufficiently large lift of the dyadic cylinder). The quickest possible death is
```
d_min = b + ceil((b log_3 2 − (c_b−1))/(1−log_3 2)),
```
one or two steps after birth; follow b with only ones until the climb crosses. Arbitrarily late finite deaths also occur for every admissible birth, by padding with zeros before the all-odd recovery. Infinite birth-to-death duration is possible in the slope model by padding with zeros forever; no claim of infinitely many positive integer realizations of that *infinite* word is made.

The finite possibilities can even be realized by arbitrarily large positive integers whose eventual convergence to 1 is certified. Use the [power completion construction](https://github.com/eliottcassidy2000/abstract-structures/blob/d0feb7d2e2183eb96858fe6df528fa8716ba751e/concepts/guarded-computation/collatz-parity-power-completions-and-smooth-height-obstruction.md): the terminal value of the cylinder lies in a progression of modulus 3^{s_d} with unit residue if s_d≥1 (its last odd followed by halvings gives a nonzero mod-3 value). Since 2 generates (ℤ/3^k)×, terminal powers of two occur at arbitrarily large exponents and the corresponding seeds give the same marked first birth and death. If s_d=0 the modulus is 1. In particular, large smooth or topological persistence time does not separate a convergent integer from a boundary tape.

## 3. The named pairs

| Seed | First drop (time, value) | First return to ≥ seed |
|---|---|---|
| 3 | (4,2) | none |
| 4 | (1,2) | none |
| 10 | (1,5) | none |
| 11 | (5,10) | none |
| 31 | (56,23) | (57,35) |
| 32 | (1,16) | none |

These are actual finite integer orbits, checked to 1; the ensuing {1,2} cycle is below every listed seed. Thus 31, with the longest first ascent, has just a one-step bar. The other five bars never die. This explicitly separates first-drop and re-crossing persistence; neither measures pairwise merger or the separate [31/32 two-square tape threshold](https://github.com/eliottcassidy2000/math/blob/11fc8c9426346ccde0a993e07c05ea155401578c/research/fermat-collatz-sharp-32-square-join-every-ascent-depth.md).

## What a smoothing would have to add

The flag complex does not infer which root edge flips: it only records the flips and when a loop gets filled. The power completions show that no bound on its bar length, uniform in all positive seeds, can give the descent theorem. A concrete next arithmetic target is to control the carry-dominated, bounded-height lifts below the word's affine cutoff, and to exclude a *single marked integer* surviving every horizon. On the pure dyadic completion a continuously nonincreasing one-step height is constant (by density of positive integers and of periodic points of the binary shift, then by a dense orbit); a changed smooth atlas that preserves this topology cannot remove that obstruction. The [two-height compactification](https://github.com/eliottcassidy2000/math/blob/3e797b779d16eb40e80ad01ccb222ab109137e1e/research/collatz-two-height-compactification-lyapunov-equivalence.md) retains the integer mark, but constructing an independently decreasing height is still open.

## Replay

Exhaust every parity word through horizon 17 and compare the spectrum above. The symbol 0 in the replay's death field means no death observed through the chosen horizon.

```javascript
const T=x=>x%2n?(3n*x+1n)/2n:x/2n;
const examples=[];
for(const n of [3n,4n,10n,11n,31n,32n]){
  let x=n,t=0,b=0,d=0,down=0n,up=0n;
  while(x!==1n){x=T(x);++t;
    if(!b&&x<n){b=t;down=x;}
    if(b&&!d&&x>=n){d=t;up=x;}
  }
  examples.push([Number(n),b,d,Number(down),Number(up)]);
}
if(JSON.stringify(examples)!==JSON.stringify([
  [3,4,0,2,0],[4,1,0,2,0],[10,1,0,5,0],
  [11,5,0,10,0],[31,56,57,23,35],[32,1,0,16,0]])) throw Error('orbit');
const L=17,A=[1n],D=[1n],c=[0];
for(let i=1;i<=L;i++){A.push(3n*A[i-1]);D.push(2n*D[i-1]);let j=0;while(A[j]<D[i])++j;c.push(j);}
const seen=new Set();
for(let w=0;w<1<<L;w++){
  let s=0,b=0,d=0;
  for(let i=1;i<=L;i++){s+=(w>>(i-1))&1;
    if(!b&&s<c[i])b=i;
    else if(b&&!d&&s>=c[i])d=i;
  }
  if(b)seen.add(b+':'+d);
}
for(let b=1;b<=L;b++)for(let d=0;d<=L;d++){
  const ok=c[b]>c[b-1]&&(d===0||(d>b&&c[d]===c[d-1]&&c[d]-c[b]+1<=d-b));
  if(seen.has(b+':'+d)!==ok)throw Error('birth/death '+b+':'+d);
}
console.log(examples,seen.size);
```
