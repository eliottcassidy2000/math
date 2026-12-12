# A 51-rectangle three-factor cover must use exactly nine unbalanced cuts per axis

Strengthens the [51 lower bound and six-unbalanced necessary condition](https://github.com/eliottcassidy2000/math/commit/57029132eab5f2be2197658a134da2b8649ae0cb). Write D for the six-by-six off-diagonal matrix, and assume 51 product cuts cover D^(tensor 3). In every coordinate:
* Exactly nine cuts are unbalanced, all of sizes 2+4.
* Every ordered distinct pair lies in exactly 15 cuts, so EVERY two-coordinate slice is tight.
* The small sides of the nine unbalanced cuts form a cubic multigraph on six labels. Of the nine, three have the small side as source and six as sink, or conversely.

This does not yet exclude the 51 case, but removes all mixed slack profiles from it.

## Counting a 15-slice with exactly two unbalanced cuts

We use the published local lemma that a label with only balanced cuts on an outgoing side needs at least eight source appearances (and dually for incoming). In any 15-rectangle two-axis slice, if an axis has exactly two unbalanced cuts and both are 2+4, their small sides must have opposite orientations. If both are sources of size two, there is a label outside the union of their small sets. It needs at least eight balanced outgoing appearances. Among the thirteen balanced cuts at most five can then serve it incoming, contributing at most 15 incoming incidences, and the two small-source cuts add only four, for a total of at most 19 instead of 20. Reverse directions if both small sides are sinks.

For global axis i, let U_i count unbalanced cuts and Delta_i be the deficit in total pair incidences from 51*9. The previous note shows min U>=6 and max Delta<=9. Thus no 1+5 cuts occur once min U>=7. At least 21+Delta_i of its 30 pair slices have exactly 15 rectangles.

## Exclude six, eight, and seven

If U_j=6, these six cuts must cover at least two spots in each of at least 27 exact slices in another axis i. They have capacity exactly 54, so Delta_i=6, both other axes also have U=6, and each of these cuts is balanced on i and only hits exact slices. All unbalanced cuts are therefore 2+4. In each exact slice precisely two are present from axis j, one of each orientation by the local argument. Hence each orientation consists of three balanced cuts in axis i with mutually disjoint pair support. This is impossible: two balanced cuts have disjoint pair support only if their source triples are complements, so a third cannot be disjoint from both.

Now U>=7 and every unbalanced cut is 2+4, so Delta_i=U_i. For any label u in axis i, let t_u count how often it is on the small side of an unbalanced cut. Its combined outgoing-plus-incoming degree across all cuts is 153−U_i+2t_u, at least 150. If U_i=8, this forces t_u>=3 at every label although sum t_u=16, impossible.

Suppose U_j=7, and consider any other axis i. Split j's seven 2+4 cuts into the two small-side orientations, with minority at most three. Three arbitrary directed cuts on six labels cover at most 24 distinct ordered pairs (finite audit below). In an exact slice with no minority, there must be at least three majority cuts, by the two-unbalanced lemma; all other exact slices need at least one majority cut unless they have at least three minority cuts. The latter possibility must be accounted for: a slice receiving three minority cuts uses three of their at most 27 incidences, rather than one. If x such slices exist, the number of exact slices met by the minority is at most 27−2x. In fact the simultaneous geometric bound needed below is sharper when x>0, as follows.

For three cuts on six labels, write a_j for the cardinality of the j-th source and A_j for its set. If c=|A_1∩A_2∩A_3| |A_1^c∩A_2^c∩A_3^c| counts triply covered pairs, then **union size plus c/2 is at most 24**. This statement is checked explicitly in the finite audit. Thus if E>=28 exact slices and x of them can use zero majority, the majority incidence count is at least 3E−2|union|−x >=3E−48. If the minority has m<=2 cuts, it has union size at most 9m and there is no triple overlap. The majority incidence lower bound is 3E−18m >=84−18m, exceeding the majority capacity 9(7−m) for every m<=2. Hence minority has three, majority four, and 3E−48<=36 forces E=28, Delta_i=7 and equality everywhere. The finite audit additionally shows equality |union|+c/2=24 only at c=0. So the minority covers exactly 24 exact slices, and the majority covers each of those once, the four other exact slices thrice, and no other pair. All four majority projections on i are balanced, by the exhausted 36-incidence budget.

Since U_i=7, the six labels each have t_u>=2 and sum t_u=14, so only labels with t_u>2 can touch a nontight directed pair. There are exactly two distinct nontight directed pairs (E=28) and total excess two. They must therefore be the two directions between a single exceptional pair of labels. The minority's union avoids both of those directed pairs, hence all three of its first-coordinate cuts put the exceptional labels together. The audit shows that three such cuts attaining union 24 must be the source cuts of a partition into three pairs, or their reverses; in either case the union is symmetric under reversing directed pairs. The required majority multiplicity is therefore symmetric, with value three on four ordered pairs. But for four balanced cuts with symmetric multiplicities every label appears in exactly two source triples: the difference m(u,v)−m(v,u) is the difference of source counts, and the total source count is 12. Such a bank cannot give multiplicity three to any pair. Contradiction.

## The forced nine profile

All U_i must now be nine, so Delta_i=9 and every slice has exactly 15 columns. The degree equation gives t_u=3 at every label. If p small sides in the axis are sources and a_u of them contain u, its outgoing degree is 3R_u+6a_u+12−2p=75, with R_u its balanced outgoing count. Thus p is divisible by three. It cannot be 0 or 9: then each exact slice in another axis needs at least three of these same-orientation unbalanced cuts, for 90 incidences from a capacity of 81. Hence p is three or six.

```js
const pairs=[];
for(let i=0;i<6;i++)for(let j=0;j<6;j++)if(i!==j)pairs.push([i,j]);
const C=Array.from({length:62},(_,i)=>i+1);
const X=C.map(m=>pairs.reduce((z,[i,j],k)=>z|((m>>i&1)&&!(m>>j&1)?1<<k:0),0));
const pc=x=>x.toString(2).replaceAll("0","").length;
for(let i=0;i<62;i++)for(let j=0;j<=i;j++)for(let k=0;k<=j;k++){
 const u=pc(X[i]|X[j]|X[k]), c=pc(X[i]&X[j]&X[k]);
 if(2*u+c>48 || (2*u+c===48 && c!==0))throw Error([i,j,k,u,c]);
 const a=[C[i],C[j],C[k]];
 if(u===24&&a.every(m=>(m&3)===0||(m&3)===3)){
  const b=pc(a[0])===4?a.map(x=>63^x):a;
  if(b.some(x=>pc(x)!==2)||(b[0]|b[1]|b[2])!==63)throw Error(a);
 }
}
```
