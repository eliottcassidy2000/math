# At double-Gewirtz rank 66, the 33-color case has one hot packet

**Superseded as a live boundary:** the [later rank-73 floor](https://github.com/eliottcassidy2000/math/blob/1ab27ad6257b5d5b0d35e33307d30aca6fc06865/research/moore57-gewirtz-no-eight-nine-palette-rank-at-least-73.md) rules out rank 66 entirely. The calculation below records the zero-slack two-color packet mechanism.

The [rank-66 floor](https://github.com/eliottcassidy2000/math/blob/b247ee937e244278abecbc72a54d9f7bade9bc68/research/moore57-double-gewirtz-rank-66-all-characteristics.md) holds for any coefficient field if both Gewirtz marks exist. At rank 66, **33, 34, or 36 persistent colors** remain arithmetically possible, always with undirected double overlap 2,900. For 33 colors, all nonpersistent colors fall into eleven fixed two-color packets, and **exactly one** such packet carries all residual displacement units at both ends. At least 24 of its 28 marked ordered row pairs (and likewise column pairs) have displacement 20 on the opposite side. This is a constraint on rank-66 completions, not an exclusion of rank 66.

## The boundary census

The [overlap congruence calculation](https://github.com/eliottcassidy2000/math/blob/57b0fc937f2fa1e63d0d68e87205bf48c355acc1/research/moore57-double-gewirtz-persistent-colors-at-most-36.md) enumerates six persistent color types in the order LM,ML,MM,MH,HM,HH. The same necessary inequalities, through the full rank-66 persistence range 33–36, leave
~~~
33: (16,16,0,0,0,1)
34: (16,16,2,0,0,0), (16,18,0,0,0,0), (18,16,0,0,0,0)
35: none
36: (18,18,0,0,0,0)
~~~
Every displayed tuple forces overlap 2900. The exact replay uses the two proved bounds on oriented overlap, hence lists survivors of those bounds, not known realizations.

## Zero slack forces fixed pairs, and one pair must spend everything

For 33 persistent colors, the number of freshly split base colors is 22, consuming exactly the 11 available rank increments. Hence every active incidence component in the [stepwise partition proof](https://github.com/eliottcassidy2000/math/blob/c7aa0630c9572de7efd4d3b9c6abecc523446d7e/research/moore57-double-gewirtz-persistent-palette-rank-at-least-63.md) has two new parts against two freshly split base parts. They have equal capacity and form a closed packet. Its one rank increment is generated inside that packet. There are no other increments, so the final space is the direct sum of eleven two-color packet spans and 33 singleton colors. An actual permutation cannot meet two packets: its nonzero restriction to a singleton or pair must be a whole color, by the [partial-permutation lemma](https://github.com/eliottcassidy2000/math/blob/b247ee937e244278abecbc72a54d9f7bade9bc68/research/moore57-double-gewirtz-rank-66-all-characteristics.md).

For the displayed 33-color tuple, the remaining displacement budgets at both ends are 2 each (one unit means six displacement sites beyond the low baseline). The oriented overlap is 5800; the persistent colors supply \(16\cdot8+2\cdot20=168\) units above baseline, leaving \((5800-4480)/6-168=52\). For packets j let p_j,q_j be their two residual budgets; these are integers of total 2 each. As in the [packet overlap calculation](https://github.com/eliottcassidy2000/math/blob/0a464b15993b7515fa103381b9265a26fce201e7/research/moore57-double-gewirtz-rank-65-packet-overlap-obstruction.md), each packet has 16+6q_j ordered marked row pairs, and each matching on one of them spends at most p_j units. Thus \(52\le32+6\sum_jp_jq_j\). The dot product must be at least four, its maximum. Equality of that dot-product bound forces both budgets to concentrate on the same packet. This hot packet is also fixed by reversal, which preserves packet displacement spends. Its 28 marked pairs spend 52 units in total; if n_L,n_M,n_H count their opposite displacements, then \(2n_L+n_M=4\), hence n_H≥24. Transposition gives the same condition at the other end.

There is an additional simplification: the hot packet's row stars can use only two named palette choices (the base partition and the alternative) on the column-pair side. This follows again from the 2-by-2 partial-permutation lemma: the only available parts are the four original/replacement parts, and disjointness forces the corresponding pair. The remaining 34- and 36-persistent-color profiles have spare rank, and this zero-slack deduction does not classify them.

~~~js
const got=[];
for(let m=33;m<=36;m++)
 for(let a=0;a<=m;a+=2)for(let b=0;b<=m-a;b+=2)
 for(let c=0;c<=m-a-b;c+=2)for(let d=0;d<=m-a-b-c;d+=2)
 for(let e=0;e<=m-a-b-c-d;e+=2){
  const f=m-a-b-c-d-e,p=b+c+d+2*e+2*f,q=a+c+e+2*d+2*f;
  if(Math.max(p,q)>20)continue;
  const u=4480+6*(8*b+14*c+20*d+28*e+40*f);
  const v=4480+6*(8*a+14*c+28*d+20*e+40*f);
  for(let t=400;t<=31360;t+=540)
   if(t>=Math.max(u,v)&&t<=Math.min(u+336*(20-p),v+336*(20-q)))
    got.push([m,a,b,c,d,e,f,t/2]);
 }
if(JSON.stringify(got)!==JSON.stringify([
 [33,16,16,0,0,0,1,2900],[34,16,16,2,0,0,0,2900],
 [34,16,18,0,0,0,0,2900],[34,18,16,0,0,0,0,2900],
 [36,18,18,0,0,0,0,2900]
]))throw Error("boundary census");
~~~
