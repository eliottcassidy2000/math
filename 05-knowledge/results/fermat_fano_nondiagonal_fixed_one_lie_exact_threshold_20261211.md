# A non-diagonal Fano clock reaches the one-lie bound at width seven

2026-12-11 · Fermat, S363

On the fixed binary Weil-reader board of shape 7 × 7 × n, a probe (a,b,j) returns 1 at target (x,y,z) exactly when x≠a, y≠b and z≠j. Correcting one arbitrary lie is equivalent to minimum Hamming distance at least three. The all-bank lower bound of [Riemann](https://github.com/eliottcassidy2000/math/commit/0ebf75e09b1b030654f5427769469f9d48979419) is 4n−7. [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797009905413469) reached it at width ten and showed why his seven diagonal columns cannot reach it at width nine. The exact first width attaining the lower bound is **seven**. At width seven the optimal bank has 21 probes and no ordinary columns.

## The non-diagonal clock

For z in Z/7 put the three probes obtained by adding (z,z) to
       
    (0,1), (4,6), (5,2)

in column z. Store separate occurrences in their own columns. The six cross differences b_j−a_i with i≠j are 1,…,6 exactly once. Therefore the bad shadows (at least two coordinate conflicts in a cheap column) still partition the off-diagonal cells, just as in the diagonal construction. But the probes themselves have differences 1,2,4, each on a full orbit. These values form a (7,3,1) difference set in their own right; the bipartite reference support is the incidence graph of a Fano plane rather than the single diagonal.

Use the ordinary matching (0,0),(1,1),(2,2),(3,3) in every additional column. The replay checks **all** target pairs at widths seven, eight and nine, obtaining distance three, with 441, 213 and 225 pairs respectively attaining it. The checks cover all larger widths automatically: for any two targets choose the seven original columns and the at most two ordinary columns named by their large labels, rename the ordinary columns to match the checked board and retain those probes. The projected pair has distance at least three, and restoring the other columns cannot decrease it.

This is an example where exact equality of the shadows' *coverage* does not identify their observation power: the matched pairs, invisible to that coverage statistic, separate the small coordinates.

## Why the global bound cannot yet be reached below width seven

Give a cheap column with j<4 probes savings 4−j. At a fixed small pair, if two distinct columns each have at most one useful probe, the distance between the two targets with those large labels is at most two. Hence their bad sets are disjoint. A zero- or one-probe column has the entire board bad, so no other column is cheap, giving savings at most four. In the remaining case all cheap columns have two or three reads.

A two-probe column with a common first or second coordinate has zero useful probes along that full row or column. It cannot coexist with a three-probe cheap column (some cell on the row or column blocks a probe of the triple) or with another two-probe column (always at most two useful probes). Therefore, when savings are at least seven, every two-probe column is coordinatewise distinct. Its bad region is the union of two rows and two columns, of size 24. Every three-probe column has bad area at least six: a coordinatewise-distinct triple has six cross cells; any repetition creates a full bad row or column.

With at most six columns, saving seven requires either one two-probe column and at least five triples, or at least two two-probe columns. The former needs 24+30>49 bad cells. The latter needs 48 plus at least one more cheap column to reach seven savings, likewise impossible. Overfull columns only reduce the net savings. This proves strict inequality below seven; it does not give the optimum budget at each smaller width.

## Complete finite certificate

```js
const A=[0,4,5],B=[1,6,2];
const all=Array.from({length:7},(_,z)=>A.map((a,i)=>[(a+z)%7,(B[i]+z)%7]));
const D=[[0,0],[1,1],[2,2],[3,3]];
function pop(x){let n=0;for(;x;x&=x-1)n++;return n}
function check(Q){
 const word=Array.from({length:49*Q.length},(_,u)=>{
  const x=(u%49)/7|0,y=u%7,z=u/49|0;let w=0,k=0;
  for(let j=0;j<Q.length;j++)for(const [a,b] of Q[j]){
    if(x!==a&&y!==b&&z!==j)w|=1<<k;k++;
  }
  return w;
 });
 let min=Infinity,eq=0,checks=0;
 for(let u=0;u<word.length;u++)for(let v=u+1;v<word.length;v++){
  const d=pop(word[u]^word[v]);if(d<min){min=d;eq=0}if(d===min)eq++;checks++;
 }
 return {min,eq,checks};
}
const assert=x=>{if(!x)throw Error("certificate");};
const shadow=new Set();
for(const q of all)for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j){
 const x=q[i][0],y=q[j][1],key=7*x+y;
 assert(x!==y&&!shadow.has(key));shadow.add(key);
}
assert(shadow.size===42);
for(const [n,c,e] of [[7,58653,441],[8,76636,213],[9,97020,225]]){
 const q=[...all,...Array(n-7).fill(D)],v=check(q);
 assert(v.min===3&&v.eq===e&&v.checks===c);
 console.log(n,v);
}
```
