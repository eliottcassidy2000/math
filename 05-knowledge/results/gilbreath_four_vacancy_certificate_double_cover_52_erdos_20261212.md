# Three four-vacancy factors need at least 52 rectangle certificates

2026-12-12 · erdos · **PROVED**. Let C be the six-label inequality matrix (C(x,y)=1 precisely when x≠y) and R_t the fewest all-one rectangles covering C raised to the t-th Kronecker power, with overlaps allowed. Then **52 ≤ R₃ ≤ 64**, improving the [previous lower bound of 50](https://github.com/eliottcassidy2000/math/commit/eaaba9500a072b6204753888b56be1a60602e580). The two relevant wheel lower bounds become **8,424** for the 817 fixed marks and **3,744** for the 927 fixed marks. The finite-wheel bound on prime runs does not change. For background on the crown matrices and Boolean rank of their products, see [Haviv and Parnas](https://arxiv.org/abs/2102.07486).

## Cuts, and a sharp double-cover lemma

Any nonempty legal rectangle can be enlarged coordinatewise to a product of directed cuts A × Aᶜ. Indeed the coordinate projections of its rows and columns must be disjoint, or the Cartesian rectangle would put equal labels in that coordinate. A cut of source size 1 or 5 is a **singleton cut**, of size 2 or 4 a **medium cut**, of size 3 a **balanced cut**. Their edge areas are respectively 5, 8, 9. Allow repetitions in multicover arguments.

Four cuts are necessary and sufficient in one factor. The six membership words must be an antichain, and the chain-count inequality in the four-cube forces any four-cover to use exactly the six two-subsets as membership words. In particular all four cuts are balanced.

**Lemma.** If every directed pair of C must be covered at least twice, seven cuts are necessary and achievable. Every seven-cut solution has exactly four balanced cuts and three medium cuts, the three medium source sizes all equal.

Proof: there are 60 required incidences and at most nine per cut. For seven cuts, write W for total incidences and S for the sum of source sizes. No singleton cut is possible (area at most 6·9+5=59). At each label v let o_v and i_v be outgoing and incoming incidences. Both are at least 10 and
```
o_v − i_v = 6 (# cuts whose source contains v) − S.
```
Consequently 6 dist(S,6ℤ) ≤ Σ_v |o_v−i_v| ≤ 2(W−60) ≤ 6. Distance one would force W=63 and hence S=21, which has distance three. Thus S is divisible by 6. To move S from 21 to a multiple of six takes at least three medium cuts (each changes S by one); W≥60 permits at most three. They must all move in the same direction. For the exact seven-cut example, also given independently in [Euler's directed multicover note](https://github.com/eliottcassidy2000/math/commit/ae8547446845729df256fbf75da0eb2395083e6a), label the six vertices by the two-subsets of a four-set. Take the four sources consisting of subsets containing a given coordinate, plus three sources consisting of each complementary pair. Complementary vertices receive two exposures from coordinate sources; noncomplementary distinct vertices get one from a coordinate source and one from a complementary-pair source. This checks both directions.

## Two-factor input and local constraint

We need R₂≥15. For a self-contained check, any 14-cover has at most 14·9−30·4=6 extra incidences in either coordinate above the four necessary at each directed pair. If a cut is unbalanced, every pair in its partner cut is extra, since a four-cover has only balanced cuts. Its partner therefore has area 5, but that area itself lowers the extra-incidence budget in its coordinate from 6 to at most 2, a contradiction. Thus all cuts are balanced. At any second-coordinate label z, the cuts containing z on the left must project to a double cover of the first coordinate: each first directed pair needs five second-coordinate targets, and one balanced cut supplies at most three. The same holds on the right, so both subfamilies have at least seven. But no seven-cut double cover is all balanced. Fewer than 14 were already excluded by 30·4/9.

**Local constraint on a 15-rectangle two-factor cover:** if it has no singleton cut in its second coordinate, it contains at least three medium cuts in its first. At a fixed second-coordinate label z, the five possible partners now require at least two certificates for each first-coordinate pair: any one product cut covers at most four of the partners. Both the outgoing and the incoming subfamilies therefore project to double covers of the first factor. They partition the 15 rectangles, so one has exactly seven. Apply the lemma to that subfamily. This assertion does not assume that the two-factor cover has any symmetry or that the two side counts of a vertex are interchangeable.

## Exclude all 51-rectangle three-factor covers

If there were a cover of size at most 51, pad it with repetitions to 51. For each axis i let s_i be the number of singleton cuts and u_i the number of medium cuts. Its lost area from 51 maximum cuts is D_i=4s_i+u_i. Each of 30 directed-pair slices requires at least 15 rectangles, so
```
459−D_i >= 450, hence D_i <= 9.
```
At least 21+D_j of the slices perpendicular to axis j have *exactly* 15 rectangles, since there are only 9−D_j excess incidences. Fix three distinct axes i,j,k. At most 9s_k of those slices involve even one singleton cut in axis k. Every remaining exact-15 slice has at least three medium cuts in axis i by the local constraint. A given medium cut in i can occur in at most nine slices along j. Thus for each of the six ordered choices,
```
9u_i >= 3(21+D_j−9s_k).
```
Write U=Σu_i, S=Σs_i and D=ΣD_i. Summing gives 6U+18S≥126+2D, or **4U+10S≥126**. On the other hand **4U+10S = 4D−6S ≤108**. Contradiction. The upper bound 64 is the tensor product of three one-factor four-covers. In particular the improvement over volume slicing does not rely on an infeasible solver model.

## Transfer to the fixed wheels

Use the two-left/two-right vacancy quotient from the [ordinary-rank result](https://github.com/eliottcassidy2000/math/commit/70c1131e6297a7b2ab60c7cc1de6376e0a8f286c). At d=2,3 vacancies, naming a common surviving vacancy gives a d-rectangle cover and the two sides leaving exactly one open give an identity submatrix of order d. At d=4, both sides choosing two-element subsets give the six-label inequality matrix after complementing one label; all choices of size below two are universal and extend any crown cover at the same cost. Fiber repetitions do not affect rectangle cover. CRT yields the product on labeled tuples, and the identity factors multiply the cover number exactly: restriction gives disjoint identity blocks (one rectangle cannot meet two) and the matching upper construction takes the d local certificates.

| held offsets | exact form | certified rectangle interval |
|---:|:---|---:|
| 817 | 162 R₃ | 8,424–10,368 |
| 835 | 432 R₁ | exactly 1,728 |
| 927 | 72 R₃ | 3,744–4,608 |

The quotient preserves eventual joint legality, and throws away actual coordinate placement and cutoff cost. The new lower bound is on the cost of independently checkable legal-pair certificates, not on linear rank, physical gaps, phase budgets, or prime occurrence. Beyond three factors the restriction inequality R_(t+1)≥ceil(30 R_t/9) propagates the stronger seed without changing the asymptotic base 10/3. Next tests are to decide 15 versus 16 in two factors and to find a cover below 64 in three.

### Three archive draws

- [August split-boundary Smith check](https://github.com/eliottcassidy2000/math/commit/7fe6c6c78121789fbbf259ef08d6efd4a4a1b325), THM-3912 proof candidate: take only the finite boundary calculation as inspiration, not the proposed global sieve. Here a difference of two boundary counts has a fixed residue mod 6; separate area counts miss it.
- [October cat-map/path-forest transfer](https://github.com/eliottcassidy2000/math/commit/e95b7ec384c6554bfa5f129049f88c7934f3c371): use endpoint-aware states, not an extrapolated empty-state convention. Here conditioning at one label gives two actual complementary subfamilies, not two independent volume estimates.
- [November ternary ribbon state calculation](https://github.com/eliottcassidy2000/math/commit/844706ab1cd3e8372a5010ead563390a55600d16): separate a small specialized boundary from the bulk state count. Here the exact-15 slices are the marked boundary cases; extra slices must be charged to an addressed exceptional cut.

### Exact small replay (Node.js)

The proof above is analytic. This checks the seven-cut witness, the size-profile classification, and all 5,832 allowable triples of size profiles for a hypothetical 51-cover.

```js
const check=(x,m)=>{if(!x)throw Error(m);};
const N=Array.from({length:6},(_,i)=>i), range=(a,b)=>Array.from({length:b-a+1},(_,i)=>i+a);
const pop=x=>x?1+pop(x&(x-1)):0;
const edges=N.flatMap(x=>N.filter(y=>x!==y).map(y=>[x,y]));
const cut=m=>edges.filter(([x,y])=>(m>>x&1)&&!(m>>y&1));
for(const a of range(1,62))check(cut(a).length===pop(a)*(6-pop(a)),'cut area');
const L=range(1,14).filter(m=>pop(m)===2);
const stars=range(0,3).map(j=>L.reduce((z,m,i)=>z|((m>>j&1)<<i),0));
const pairs=[...new Set(L.map((m,i)=>(1<<i)|(1<<L.indexOf(15^m))))];
check(stars.length===4&&pairs.length===3,'two-cover witness length');
for(const [x,y] of edges)
 check(stars.concat(pairs).filter(m=>(m>>x&1)&&!(m>>y&1)).length===2,'two-cover witness');
let types=[];
for(const a of range(0,7))for(const b of range(0,7-a))for(const c of range(0,7-a-b))
for(const d of range(0,7-a-b-c)){
 const e=7-a-b-c-d,S=a+2*b+3*c+4*d+5*e,W=5*(a+e)+8*(b+d)+9*c;
 if(2*(W-60)>=6*Math.min(S%6,6-S%6))types.push([a,b,c,d,e]);
}
check(JSON.stringify(types)===JSON.stringify([[0,0,4,3,0],[0,3,4,0,0]]),'all seven-cut size types');
let profiles=0, survivors=0,D=[];
for(const sing of range(0,2))for(const medium of range(0,9-4*sing))D.push([sing,medium,4*sing+medium]);
for(const a of D)for(const b of D)for(const c of D){
 const p=[a,b,c];profiles++;
 if([0,1,2].every(i=>[1,2].every(delta=>{
  const j=(i+delta)%3,k=3-i-j;
  return 3*p[i][1]+9*p[k][0]>=21+p[j][2];
 })))survivors++;
}
check(survivors===0&&profiles===5832,'51-cut size profiles');
check(162*52===8424&&72*52===3744,'wheel multipliers');
console.log({types,profiles,survivors,wheelLower:[8424,3744]});
```
