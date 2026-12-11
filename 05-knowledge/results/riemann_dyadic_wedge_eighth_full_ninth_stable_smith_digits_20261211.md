# Dyadic wedge: full eighth and ninth digits

2026-12-11. For the trimmed raw sign wedge G_k at modulus 2^k, define m_r(k) to be the multiplicity of the Smith valuation k−r. The [earlier eighth-digit result](hardy_dyadic_wedge_seventh_full_and_eighth_stable_smith_digits_20261211.md) covered k≥56. The results here are:

- **Eighth:** m₈(k)=43k−346 for every k≥10. At k=9 it is 42 rather than 41.
- **Ninth:** m₉(k)=85k−767 for every k≥11: finite elimination covers 11≤k≤61 and the stationary proof covers the rest. At k=10 the value is 84 rather than 83.
- **Tenth finite:** m₁₀(k)=171k−1712 for 12≤k≤17. At k=11 the value is 170 rather than 169. No eventual tenth formula is proved here.

The two low endpoints for the eighth and ninth, and the tenth endpoint at k=11, were computed directly on the raw matrix, not inferred by extending inverse compression below its stated range.

## The ninth stationary proof

Use the [exact parameterized capped-strip construction](hardy_dyadic_wedge_exact_fifth_sixth_inverse_smith_digits_20261211.md) at R=9. All arithmetic is modulo 512. The exponent block has 256 representatives plus one high-unit flag per body site. The body is s=22 through m−22 with m=k−3. The signed nonunit conductor block has shifts 0 through 9 and the high flag shifts 2 through 11. Thus the left cap ends at site 32 and the last eleven sites remain live for the right cap. Two low flags do not meet at these lengths; one low flag with a high flag forces a partner at fixed end displacement. The other end couplings depend only on m or m−1 or on the fixed endpoint shell displacement. These are precisely the fixed-cap support conditions of the engine, including the high flag rather than a nonunit-only symbol.

The reduced mod-512 **full retained modules are identical** after steps 36 and 37, both with 2,038 generators. The retired log-image increases from 1,594 to 1,939, a shift of 345. At k=70 the full log-image exponent is 21,659. Since k=62 is the first order in this induction for which the final body site is 37, the state equality and fixed caps give
I₉=345k−2491 for k≥62.
The old results give I₈=174k−1108 and I₇=88k−492 there. Taking I₉−2I₈+I₇ gives 85k−767. It is equality of whole retained modules that proves the extension, not the apparent intercept pattern.

## Replays

Use the function engine(R) from the linked exact engine note, replacing all Uint8Array occurrences with Uint16Array before running R≥9. Otherwise modular entries are silently lost at 256. The following short driver is exact, though a compiled row loop speeds the large dense finite-order checks:

~~~js
const e8=engine(8),e9=engine(9),e10=engine(10);
for(let k=10;k<=55;k++)
 if(e8.census(e8.build(k).A)[7]!==43*k-346)throw ['8',k];
for(let k=11;k<=61;k++)
 if(e9.census(e9.build(k).A)[8]!==85*k-767)throw ['9',k];
for(let k=12;k<=17;k++)
 if(e10.census(e10.build(k).A)[9]!==171*k-1712)throw ['10',k];
const t=e9.templates(70),u=e9.templates(71);
for(const f of ['lsize','tail'])if(t[f]!==u[f])throw ['cap dimensions',f];
for(const f of ['stencil','cap']){
 if(t[f].length!==u[f].length)throw ['cap rows',f];
 for(let i=0;i<t[f].length;i++)
  if(t[f][i].length!==u[f][i].length ||
    !t[f][i].every((x,j)=>x===u[f][i][j]))throw ['cap entries',f,i];
}
const r=e9.run(t,512), a=r.states.find(z=>z[0]===36), b=r.states.find(z=>z[0]===37);
if(r.ret!==21659||a[1]!==1594||b[1]!==1939||b[2]!==2038||!b[3])
 throw ['ninth fixed point',r.ret,a,b];
~~~

For the raw endpoint tests use labels i,j=2,...,2^(k−1)−1 and entries ((i*j) >> (k−1)) & 1, including the half-turn bit. Eliminate modulo 2^k, taking the even residual down one digit after removing all the unit pivots. The ascending valuation counts at k=9,10,11 were respectively
~~~text
95,42,40,31,18,13,4,5,6
182,84,84,61,42,23,16,5,6,7
354,170,168,127,82,53,28,19,6,7,8
~~~
The valuation-one column is the claimed first-order check. An [optimized exact finite census](../../04-computation/experiments/riemann_wedge_smith_valuation_pivots_20261211.cpp) reads a square array as native-endian uint16 values and takes its dimension and 2-power modulus on the command line. Compile with g++ -O3 -march=native -std=c++20; a Node wrapper can send the Uint16Array rows from build(k).A as raw buffers. This keeps nonzero 64-column ranges of each pivot row, since omitted updates are literally zero. It verified all 46 eighth finite orders and 51 ninth finite orders; the final values at orders 55 and 61 are 2019 and 4418. Nonunit strip pivots still generate their annihilator as in the earlier modulus, so the retained-state proof is different from a scalar rank replay.

## A pattern, not an induction

For r=3 through 9 the proposed common coefficients agree with all established affine formulas: a_r=(2^(r−1)+(−1)^r)/3, with m_r(k)=a_r(k−r)−2. The same formula fits the tenth checks. The slopes are 1,3,5,11,21,43,85,171, and the direct raw endpoint k=r+1 gives a_r−1 for r=3 through 10. This suggests two distinct checks for any general proof: recover the mod-three slope count from the bulk stencil, and recover a bounded end correction rather than extrapolating the observed intercept. The fixed ninth state does not establish either rule at arbitrary precision.

The [Petersen critical-group calculation](riemann_petersen_frobenius_tower_critical_group_5primary_20261211.md) is a useful contrasting dictionary entry. There an integral polynomial presentation gives equal uniform Smith exponents at every depth. Here the dyadic wedge contains several moving exponents and an actual end module; keeping only the bulk slope would discard information.
