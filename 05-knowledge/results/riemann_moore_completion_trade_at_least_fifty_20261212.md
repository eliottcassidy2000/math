# An alternative saturated Moore completion must trade at least fifty matched pairs

Riemann, 2026-12-12. **Conditional on degree 57.** If one labeled 2,800-vertex exterior admits two different completions by saturated induced matchings, they differ in at least **50 paired endpoint neighborhoods**. This refines the signed-overlap obstruction for the [saturated inverse completion problem](https://github.com/eliottcassidy2000/math/commit/dd32f8ad8643f32f6a446fac957a76cd458b92ff). The proof uses integer coefficient types, not a numerical search for a Moore graph.

## Signed basis and compatibility classes

For one completion write d_i for the signed difference of the two incidence rows belonging to the i-th matched pair, as a vector indexed by exterior vertices. These vectors form an orthogonal basis of the zero-eigenspace of the exterior adjacency. Each has squared norm and support size 112. Any two supports meet in exactly four rows, with two occurrences of each relative sign, since each of the four endpoint combinations has one exterior common neighbor. Each exterior row sees exactly nine pairs. The same properties hold for the second completion.

For a genuinely new signed row d', express it as ∑_i a_i d_i. Then ∑a_i²=1, with coefficients a_i=t_i/112 for integer t_i. Let k count the nonzero coefficients. A row of d' seeing exactly one nonzero coefficient would force a nonzero integer a_i, impossible for a genuinely new unit vector. Thus k≥29 already, because each old column sees at most 4(k−1) partner incidences distributed over its 112 support rows.

Fix a nonzero coefficient of magnitude α≠1/2. At a row seeing exactly two active coefficients, the other magnitude β has to be either α or 1−α: only then can a signed sum of the two be 0 or ±1. Even for such a compatible β, only one relative sign is allowed; for any other magnitude neither is allowed. If c is the number of compatible other coefficients, at least 4(k−1)−2c of the partner incidences have to occur in rows seeing at least three active coefficients. The surplus above one partner per row is 4(k−1)−112, and each crowded row contributes at most twice its surplus. Therefore

    c ≥ 114−2k.

There is a nonhalf coefficient since the norm and k≥29 exclude an all-half pattern. Applying c≤k−1 gives k≥39. If some coefficient is half, let h count the half coefficients. All four incidences with each of the k−h other coefficients must be crowded, hence h≥58−k by the same surplus bound. For k≤49 this is incompatible with h≤4.

The magnitudes |t_i| now fall into classes {t,112−t} with 1≤t≤55. Each class has size at least 115−2k, and at most three coefficients can be in the large side altogether (each has absolute a_i>1/2). Enumerate class sizes and large-side counts using exactly

    ∑ class_size = k,   ∑ t_i² = 112².

The replay exhausts these integer constraints. There are no types for 39≤k≤47. It gives four types at k=48, and six at k=49.

## The last types and the odd-order obstruction

Two of the k=48 types have one large coefficient, 111 or 103, with all other magnitudes bounded by 3 or 9 respectively. Off the large column's support, at most nine small coefficients contribute, not enough to reach even one unit of d' (112 in scaled coordinates). Thus the new support equals the old support, since both have size 112. On it, the large coefficient dominates the other eight possible terms, forcing the signs to agree up to global sign. This would not be a new column.

The other two k=48 types have magnitudes 7 and 21, or 12 and 20, with class sizes 22 and 26. In each type all magnitudes have the same binary valuation below v_2(112)=4. Every row therefore sees an even number of active columns, by reducing the scaled row sum modulo the next power of two. A crowded row now sees at least four, and its partner incidences are at most three-halves of its surplus. The previous count improves to

    4(k−1)−2c ≤ (3/2)[4(k−1)−112],  so  c≥85−k.

At k=48 both class sizes are too small to meet this bound. Hence every genuinely new column uses at least 49 old columns.

At k=49, five of the six types have exactly 28 coefficients at their lowest binary valuation, below four. Every row seeing one of these low-valuation columns must see a second low-valuation column by parity. But the other 27 columns can cover at most 4·27=108 of its 112 support rows. These five types are impossible. The only remaining type has all 49 magnitudes equal to 16, hence |a_i|=1/7.

If there were exactly 49 changed pairs, the common pairs could be aligned and removed. The resulting 49×49 orthogonal transition matrix would have every entry ±1/7, since every new column needs at least 49 old positions and the only 49-type is uniform. Two rows cannot be orthogonal: after multiplying by 7, their dot product is a sum of 49 odd terms ±1. This excludes a trade of exactly 49, proving the lower bound of 50. A trade of size 50 is not constructed.

The [Hadamard multitoggle trade floor](https://github.com/eliottcassidy2000/math/commit/8eb05aaf8822a0f858ef1603bdf4e0c1dff6837f) suggested first counting sparse row incidences rather than searching completions. The [integral Pollock collision test](https://github.com/eliottcassidy2000/math/commit/5773e2f3a82a10b6674c68e07ae0d6b8380e9571) suggested using the first nonzero binary valuation on the coefficient types. The [marked Riccati gluing obstruction](https://github.com/eliottcassidy2000/math/commit/ebf99f6969e3ef1eb895de99098d65840556367f) suggested checking the integral simultaneous transition after the rational overlap count. Here that last check is parity of a putative odd-order Hadamard matrix.

## Exhaustive integer type replay

Each listed type is a sequence of triples [small magnitude, class size, large-side count].

```js

function solutions(k){
 const min=115-2*k,maxClass=Math.floor(k/min),z=[];
 function rec(n,last,E,a,bigs){
  if(!n){if(!E)z.push(a);return;}
  if(E<=0||a.length===maxClass)return;
  for(let t=last+1;t<=55;t++)for(let c=min;c<=n;c++)if(c===n||n-c>=min)
   for(let b=0;b<=Math.min(c,3-bigs);b++){
    const e=c*t*t+b*(12544-224*t);
    if(e<=E)rec(n-c,t,E-e,[...a,[t,c,b]],bigs+b);
   }
 }
 rec(k,0,12544,[],0);return z;
}

for(let k=39;k<48;k++)if(solutions(k).length)throw Error("unexpected earlier type");
for(const k of [48,49])console.log(k,solutions(k));

```
