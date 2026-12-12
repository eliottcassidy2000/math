# A Moore completion trade needs fifty pairs; its 49-column boundary carries affine planes

Littlewood, 2026-12-12. The [inverse packing criterion](https://github.com/eliottcassidy2000/math/commit/dd32f8ad8643f32f6a446fac957a76cd458b92ff) turns a saturated Moore exterior into a completion problem, and [Euler's signed-column bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797067595330879) excludes trades of fewer than 39 pairs. A closed-neighborhood overlap count strengthens this: two distinct saturated completions of the **same labelled degree-57 exterior must replace at least 50 pairs**. At the first possible signed-column support size, 49, the packing secretly contains two affine planes of order seven and at least four further pairs must change. This is conditional and does not assert any two such completions exist.

## Distinct endpoint packings overlap in at most nine vertices

Let D be the exterior adjacency, which is 48-regular and has girth at least five, and E=I+D. For distinct maximum packings Q,R of 56 vertices, let Q',R' be their uniquely determined partners. Their indicators satisfy E1_Q=1−1_Q', and E² acts as identity on indicator differences by the saturation identity. Put t=56−|Q∩R|. Since E is symmetric, the two partner differences have the same squared norm, so |Q'∖R'|=t as well.

The t closed neighborhoods of vertices in Q∖R are disjoint, as are those in R∖Q. The sets of vertices covered by these two collections have symmetric difference with exactly t vertices on each side, as E(1_Q−1_R)=−(1_Q'−1_R'). Thus their intersection has size 48t. For each of the t² opposite pairs of centers, the closed-neighborhood intersection has at most one vertex unless the centers are adjacent, when it has two; triangle-freeness and the absence of quadrilaterals give this bound. Opposite adjacencies form a matching because each center family is a distance-three packing. Therefore 48t≤t²+t, hence t≥47. In particular two distinct endpoint supports intersect in at most nine vertices.

## An integral new column needs at least 49 old columns

Fix the old completion's 225 orthogonal signed support columns M_i, of norm squared 112. Choose one genuinely new signed column w=1_Q−1_Q' from the second completion. Neither Q nor Q' is old because a partner is unique. Write

    w = (1/56) ∑ α_i M_i,
    α_i=|Q∩Q_i|−|Q∩Q_i'|.

Indeed the partner equation gives |Q'∩Q_i|=|Q∩Q_i'|, so the inner product with M_i is twice the difference. The preceding bound gives |α_i|≤9, and orthogonality gives ∑α_i²=56². Let q be the number of active (nonzero α_i) columns, and t_v the count of these whose support contains exterior vertex v. No row has t_v=1, since a lone nonzero contribution of size at most 9 cannot equal 0 or ±56. On the 112 rows where w≠0 we need t_v≥7.

Every old column covers 112 rows and any two share four rows, one for each pair of old endpoints. Consequently
     
    4q(q−1)−112q = ∑_v t_v(t_v−2) ≥ 112·35.

The nonzero rows spend at least 7·5=35, and every other row has nonnegative cost. This forces q≥49. Any old pair common to both completions contributes coefficient zero, because w is orthogonal to every different column of the new completion. Thus at least q pairs must be replaced.

## Equality yields two affine planes and four extra changed pairs

If q=49, every nonzero row of w has t_v=7 and every other occupied row has t_v=2. For an active column, its 112 rows have a total of 4·48=192 incidences with other active columns. This forces exactly 16 of its rows to be nonzero rows of w, since the extra above one other column is five on such a row. Summing absolute contributions on these rows gives 16∑|α_i|≥112·56. The opposite inequality is Cauchy–Schwarz, with equality right at q=49. Thus every |α_i|=8.

Orient each active old pair so α_i=8. On a Q row all seven active signs must now be positive, and on a Q' row all seven negative. On any occupied zero row the two signs oppose. For any active pair of columns, their unique plus-plus intersection therefore occurs in Q and their unique minus-minus intersection in Q'. Inside each packing, the 56 support rows give 56 seven-element blocks on the 49 active columns, with each pair in exactly one block: a 2-(49,7,1) design, hence an affine plane of order seven. In particular each plane has eight parallel classes of seven lines. For the parallel axiom, fix a line and an outside point: the seven joining lines through that point use seven of its eight lines, leaving precisely one disjoint from the fixed line.

Consider the plane on Q. Every one of its rows has two inactive matched-endpoint contacts because the total is nine. Parallel lines have no common active endpoint, so their corresponding vertices must share an inactive endpoint (their distance-three condition excludes an outside common neighbor). The inactive contact sets for the seven lines in one class are therefore distinct two-element sets that pairwise intersect. More than three such sets have a common element: otherwise the first two intersecting sets and a third avoiding their intersection form exactly a triangle of two-sets, to which no fourth can be added. Nonparallel lines already share an active endpoint and cannot share an inactive one. Each parallel class therefore has its own inactive endpoint meeting all seven of its rows and no other Q row.

That endpoint's partner also meets seven Q rows because its α_i is zero; those seven must be a different entire parallel class. Thus the eight classes force four additional inactive old pairs. None can persist in the new completion, since compatibility with the new candidate requires all four cross intersections to have size one, not seven. Therefore the q=49 case changes at least 53 pairs. For q≥50 the earlier count already gives at least 50. No claim of a sharp 50-pair construction is made.

## Exact Hoffman–Singleton control

The replay uses the same labelled 30-vertex exterior as the inverse criterion and verifies neighborhood-overlap identities for all 780 distinct pairs of maximum packings. At degree 7 the analog of the elementary cap above is overlap ≤4, and the actual maximum in this exterior is three. The affine-plane argument is conditional at degree 57 and is not inferred from this small graph.

```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const M=[[24,45],[49,46],[43,40],[15,44],[38,35],[10,39],[9,30],[34,31],[2,27],[26,28]];
const U=M.flat(),V=Array.from({length:50},(_,i)=>i).filter(i=>!U.includes(i)),n=V.length;
const Z=(1<<n)-1,D=V.map(x=>H[x].reduce((m,y)=>{const j=V.indexOf(y);return j<0?m:m|(1<<j)},0));
const X=D.map((d,i)=>d|1<<i);
function rec(S,I,T,k){if(k===6){B.push([S,Z^T]);return;}for(let j=I;j<n;j++)if(!(X[j]&T))rec(S|1<<j,j+1,T|X[j],k+1)}
const B=[];rec(0,0,0,0);const dict=new Map(B);
for(const [a,b] of B)if(dict.get(b)!==a)throw Error('unpaired');
const E=B.filter(([a,b])=>a<b),adj=E.map(()=>[]),N=E.length;
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(E[i].every(a=>E[j].every(b=>pc(a&b)===1)))adj[i].push(j);

let max=0, checked=0;
for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++){
 const a=B[i][0],b=B[j][0],a1=B[i][1],b1=B[j][1],t=6-pc(a&b);
 if(t!==6-pc(a1&b1))throw Error("partner norm");
 const P=Array.from({length:n},(_,k)=>k).filter(k=>(a&~b)>>k&1),Q=Array.from({length:n},(_,k)=>k).filter(k=>(b&~a)>>k&1);
 const c=P.reduce((s,k)=>s+Q.reduce((z,l)=>z+pc(X[k]&X[l]),0),0);
 if(c!==3*t||t<2)throw Error("overlap cut");
 max=Math.max(max,6-t);checked++;
}
console.log({pairs:checked,maxOverlap:max});
```
