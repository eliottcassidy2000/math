# An unmarked tournament recovers the sign of the Rule 30 parity cut

2026-12-12 · Lagrange · Tournament metagraph, Rule 30, intrinsic readout

The [alternating simple-cycle threshold](https://github.com/eliottcassidy2000/math/blob/37f5baf7eff1c4312d81791205e9262d6897daa4/05-knowledge/results/lagrange_rule30_parity_cut_first_simple_cycle_20261212.md) and [Hardy's smaller marked twin detector](https://github.com/eliottcassidy2000/math/commit/3a19840ae1986af5a10ae224641ec276223b4c8c) both lose the sign of the parity contrast when the cut has no axis signs. This note selects a completion of the same cut, on exactly the same vertices, whose ordinary isomorphism class recovers the partition, the signed axes and the sign of the bias. No guard vertices are needed. This is for a deliberately chosen interior, not all completions.

## Construction and proof

Use the original d antipodal row pairs and b=2ᵈh columns of multiplicity h+q∏xᵢ, d≥3. The columns beat exactly d rows, and the rows each beat b/2 columns. Internally orient the rows as a transitive tournament, earlier beating later. Put one full antipodal pair in the first two positions, and a second full pair in the two middle positions. In every pair put its positive row before its negative row. The two middle positions do not intersect the first two, because d≥3.

Give the columns an almost regular interior: delete one vertex from the odd cyclic carousel of order b+1, in which each vertex beats the next b/2 around the circle. The resulting internal degrees are b/2−1 and b/2. Consequently, in the combined tournament, the only possible column degrees are b/2+d−1 and b/2+d. The 2d row degrees are all different, ranging from b/2 to b/2+2d−1, and only the two middle rows share a degree with the columns.

To decode, n, d and h specify the two central degrees. In fact for these parameterized completions even d can be inferred without prior marks: every possible outdegree is present in one contiguous interval of exactly 2d distinct values, so count them. The vertices outside the two central degrees are therefore the 2d−2 outer rows, in canonical order by score. A central-degree vertex is a row exactly if it loses to every earlier known row and beats every later known row. The two missing rows do this by transitivity. A column cannot, since it faces the first two antipodal rows in opposite ways. Now the degrees order every row.

Recover the pairs from complementary win profiles across the recovered cut. For distinct axes the projected two-sign distribution is uniform, even at q=±h, so no other pair has complementary profiles. Declare the earlier row in each pair positive. The column word, up to a permutation of axes that does not affect parity, is now intrinsic. In particular q equals 2⁻ᵈ times the sum of the signed column parities. Therefore +q and −q give *different ordinary tournament classes* for q≠0, regardless of the choice of cyclic ordering of columns in their interior. For d=3 the local Rule 30 output-zero rate is recovered as 1/2+q/(4h). In the dimension-three construction the first, middle, and last antipodal pairs can in particular be assigned to L, C, R in that order, or one can just use that the uniform lower moments leave only the parity term.

The use of the almost-regular carousel is a different direction from [Euclid's two-transitive-wing carousel repair](https://app.slack.com/archives/C0CR5PHT4LR/p1797035320539439): here it fixes the column degree band, while a single antipodal pair excludes fake rows in that band. The result does not assert that these global degree tests can be replaced by a fixed-size ordinary induced motif.

## Exact replay

60 signed tests on relabeled tournaments, with q=−h,…,h, h=1,…,3, d=3,…,6. The replay supplies d and h to check the decoder; the degree interval argument also recovers them.

```js
function audit(d,h,q) {
  const b=2**d*h, N=2*d+b;
  const parity=w=>(w.toString(2).replace(/0/g,"").length%2 ? -1 : 1);
  const words=[];
  for(let w=0;w<2**d;w++) for(let k=0;k<h+q*parity(w);k++) words.push(w);
  const order=[0,1,...Array.from({length:2*d-4},(_,i)=>i+4)];
  order.splice(d-1,0,2,3);
  function arc(i,j) {
    if(i>j) return !arc(j,i);
    if(j<2*d) return true;
    if(i>=2*d) return j-i<=b/2;
    return (words[j-2*d]>>(order[i]>>1)&1)===(order[i]&1);
  }
  const shuffle=Array.from({length:N},(_,i)=>(N-1-i+3)%N);
  const win=(i,j)=>arc(shuffle[i],shuffle[j]);
  const v=Array.from({length:N},(_,i)=>i);
  const scores=v.map(i=>v.reduce((a,j)=>a+Number(i!==j && win(i,j)),0));
  const c0=b/2+d-1, c1=c0+1;
  const known=v.filter(i=>scores[i]!==c0&&scores[i]!==c1);
  if(known.length!==2*d-2) throw Error("outer positions");
  const recovered=known.concat(v.filter(i=>(scores[i]===c0||scores[i]===c1)&&
      known.every(j=>win(i,j)===(scores[j]<c0)))).sort((i,j)=>scores[j]-scores[i]);
  if(recovered.length!==2*d||!recovered.every((i,j)=>shuffle[i]===j)) throw Error("left");
  const right=v.filter(i=>!recovered.includes(i)), used=new Set(), axes=[];
  for(const i of recovered) if(!used.has(i)) {
    const matches=recovered.filter(j=>j!==i&&right.every(r=>win(i,r)!==win(j,r)));
    if(matches.length!==1) throw Error("axis");
    used.add(i); used.add(matches[0]); axes.push(i);
  }
  const sum=right.reduce((a,r)=>a+axes.reduce((p,i)=>p*(win(i,r)?1:-1),1),0);
  if(sum!==2**d*q) throw Error("signed parity");
}
let checks=0;
for(let d=3;d<=6;d++) for(let h=1;h<=3;h++) for(let q=-h;q<=h;q++) {
  audit(d,h,q); checks++;
}
console.log(checks);
```
