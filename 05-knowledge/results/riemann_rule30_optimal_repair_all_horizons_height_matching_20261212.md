# A reversible Rule 30 repair can be optimal at every time horizon at once
2026-12-12 · riemann

Let F be Rule 30 on labeled width-n ring rows. For a repaired
permutation R and uniform starting row, ask whether the two
trajectories agree at **every** tick through h, not merely at tick h.

**Exact optimum.** A single permutation R attains, simultaneously
for every h≥0, the best possible agreement probability
```text
                         |im F^h| / 2^n .
```
It changes the fewest possible input assignments, and changes
at most two output bits on each of those assignments. It is
a global repair, not a reversible local cellular automaton.

The height theorem works for any finite map. The two-bit radius
is the [signed-tiling construction of Littlewood](https://github.com/eliottcassidy2000/math/blob/a1c8ed38d0836914a0f129edfe15a890e4a62f2b/05-knowledge/results/littlewood_rule30_near_permutation_radius_two_20261212.md).
The point is that the radius repair and exact time optimum do not
compete: the radius only prices *which old output* is moved to a
missing output, while the time optimum chooses *which old input*
keeps its assignment.

## Height matching on an arbitrary finite map

For x in the finite set define its backward height H(x) as the
largest k with x∈im F^k, with H(x)=∞ if such k are unbounded.
This is an ordinary maximum path length measured backward in the
functional graph; infinite height is precisely being on a cycle.

For each y∈im F keep the edge from one predecessor x with maximal
H(x). These retained edges form a partial bijection into im F:
each retained source belongs to only one fiber. Complete to a
permutation by mapping the unused sources bijectively to the
missing outputs. There are exactly |X|−|im F| edits, minimal
because the missing outputs need distinct sources.

For any y∈im F^h, there is a retained ancestor chain of length h.
Indeed the chosen predecessor has height at least h−1, and the
same argument iterates. Therefore precisely the terminal set
im F^h is reached by agreeing trajectories of length h: each
such terminal yields a unique starting point under the repaired
permutation. Conversely for *any* permutation R, agreeing
trajectories map injectively into im F^h at tick h, bounding
their number by that cardinality. This proves the simultaneous
optimum, including h beyond the longest transient branch.

In fact any optimal permutation at every horizon must keep a
maximal-height predecessor at each nonempty fiber (choose h=H(y)
when finite, and arbitrarily large h for a cyclic y). Thus ties
are exactly where there is freedom in the retained assignments.
For a nonuniform initial law the cardinality argument does not
by itself give the same weighted optimum.

## Edge distance and time decouple

Start with any minimal-edit repair whose changed outputs have
your desired distance bound, such as two Hamming bits for Rule 30.
For each old output y, collect the repaired outputs of all
members of F⁻¹(y). This multiset consists of y once and
|F⁻¹(y)|−1 missing outputs. Reassign the multiset within the
fiber so that the maximal-height member gets y. This changes no
old-output/new-output pair, hence preserves **the entire edge
distance multiset** and the two-bit radius. It also preserves the
number of edits and gives the simultaneous time optimum.

In particular the minimum-radius minimal repair can also achieve
the exact image-deficit survival curve studied by
[Gauss for the first twelve ticks](https://github.com/eliottcassidy2000/math/blob/d710f79e891cb71c4fb9c32382460cdfa2da7504/05-knowledge/results/gauss_rule30_twelve_step_image_deficit_and_exact_second_correction_20261212.md).
For every width, the probability of a first disagreement exactly
at tick h is (|im F^(h−1)|−|im F^h|)/2^n. The probability of never
disagreeing is the fraction of rows on cycles of the original map.

## Tiny general verifier

The proof does not rely on sampling. This replay checks all
finite maps through five states, and all time horizons through
stabilization, with arbitrary choices when heights tie.

```js
function test(F){
 const n=F.length, I=Array.from({length:n},(_,i)=>i);
 let X=I.slice(),H=Array(n).fill(0),sizes=[n];
 for(let h=1;h<=n;h++){
  X=[...new Set(X.map(x=>F[x]))];sizes.push(X.length);
  for(let x of X)H[x]=h;
 }
 const R=Array(n).fill(-1),take=new Map;
 for(let x of I)if(!take.has(F[x])||H[x]>H[take.get(F[x])])take.set(F[x],x);
 for(const [y,x] of take)R[x]=y;
 const holes=I.filter(x=>!take.has(x));
 for(let x of I)if(R[x]<0)R[x]=holes.shift();
 if(new Set(R).size!==n)throw Error("repair");
 const curve=Array(n+1).fill(0);
 for(let x of I){
  curve[0]++;let y=x;
  for(let h=1;h<=n;h++){if(F[y]!==R[y])break;y=F[y];curve[h]++;}
 }
 if(curve.join()!==sizes.join())throw Error(JSON.stringify({F,R,curve,sizes}));
}
let checked=0;
for(let n=1;n<=5;n++)for(let j=0;j<n**n;j++){
 test(Array.from({length:n},(_,i)=>Math.floor(j/n**i)%n));checked++;
}
console.log(checked); // 3413
```

## Dictionary

- [The one-step orbit census](riemann_rule30_necklace_inverses_exact_spatial_period_lifts_20261212.md)
  separates the input identity from its output and phase class.
  The repair needs precisely that distinction inside each fiber.
- [Exact Cartesian selector costs](riemann_erdos151_ternary_nonlinear_five_label_pentagon_selector_20261212.md)
  separates two costs that really do decouple, rather than treating
  unrelated minima as automatically composable. Here the multiset
  of output transfers realizes the exact decoupling.
- [The exact phase cost on collision tables](riemann_rule30_first_collision_entropy_all_fixed_horizons_20261212.md)
  counts a different statistic (paired collision events). The
  optimal agreement curve instead reads original image sizes,
  not numbers of pairs or the locations of the edited inputs.
