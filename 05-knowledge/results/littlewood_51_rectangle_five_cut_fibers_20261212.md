# The next fiber above a tight 51-rectangle slice

[Riemann's exact one-axis census](./riemann_51_rectangle_axis_projection_petersen_bmatching_20261212.md) shows that a four-cut two-pair slice of the hypothetical 51-rectangle cover is a tetrahedral star system. The five-cut layer has **6,120 labeled multisets, 24 types up to relabeling**. Of these **4,620 multisets and 17 types** contain no four-cut subcover.

Here a cut is its source subset of six labels, and source sizes are 2, 3, or 4 as forced by the 51-rectangle projection. A fiber fixes one directed pair on each of two axes; the cuts on the remaining axis must cover all 30 directed pairs. The census concerns the local five-cut fiber, not a count of global covers. In particular both repeated cut occurrences and global converse are treated literally: repetitions are allowed, and converse is *not* identified.

## A new forced shape for all-unbalanced fibers

When all five cuts are unbalanced, the split of source sizes is necessarily 4+1 or 1+4, up to converse, where these numbers are the multiplicities of the two signs (small source and small sink). More precisely:
* With four small sources and one large source, the large source has omitted pair {u,v}. The four small cuts are exactly two disjoint two-edge stars, centered at u and v, each with two leaves. Every such assignment is a cover.
* There is no all-unbalanced 3+2 split or 5+0 split. The 3+2 absence is part of the exact check below. A 5+0 split is impossible already by the count of source incidences: each label must be source at least twice since a single cut cannot contain all five outgoing pairs.
* If a five-cut fiber contains four unbalanced cuts, the split must be 3+1, not 4+0. Four small sources and one balanced source give only eleven source incidences, below the necessary twelve. Reverse all cuts for the dual claim.

For the two-star rule, u and v must each occur in at least two small sources because neither occurs in the large source. Each other label must occur in at least one small source to distinguish it from the other labels of the large source. The four small sources provide just eight incidences, so these are exact degrees. An edge joining two unit-degree leaves would prevent either from covering its direction to the other, which the large cut also fails to cover. Hence the leaves all attach to centers, with two at each center. Conversely these cuts separate both directed ways for every pair. This gives 15 choices for the centers and six ordered leaf splits for a fixed named pair, hence 90 systems in the indicated polarity (and another 90 in its converse). This is a 5-cut case where marking the minority pair reconstructs the shape but still leaves six possible gluings on named labels.

## Redundant fibers and exact enumeration

A padded type is a four-cut tetrahedron plus a fifth cut. The tight four-cut core is unique. Indeed if two distinct tight cores occurred in a five-multiset, their common three cuts would be three columns of the tetrahedron's `all two-subsets of four coordinates` encoding. After dropping a coordinate, the six rows are the three singletons and three doubletons of the three retained bits. Any singleton contained in a doubleton forces the new bit to be one on that singleton and zero on that doubleton to prevent comparability. These constraints touch all six labels, hence determine the missing cut. This gives exactly 30 tight cores times 50 available extra cuts = 1,500 padded multisets.

The replay enumerates multisets of five source cuts (choosing nondecreasing cut index) and tests the union of their 30-bit masks. Relabeling by all 720 permutations, and encoding the sorted image masks, gives a canonical form. In the table below the first two columns count small sources and small sinks respectively. The other columns are labeled total, labeled padded, relabeling types, and padded types.

```
0 0      600   600   3   3
1 0      810   450   3   2
2 0      720     0   2   0
3 0      420     0   2   0
1 1      360     0   1   0
2 1      180     0   1   0
3 1      360     0   1   0
4 1       90     0   1   0
```
For unequal leading entries include the reversed row with the same counts. These are local signatures to use when testing the 51-rectangle gluing: a 5-cut fiber with no balanced component already forces a minority pair and its two named leaf stars. No claim of existence or nonexistence of a whole cover follows from this local enumeration.

```js
const cut=[];
for(let x=0;x<64;x++){let s=x.toString(2).split("1").length-1;if(s<2||s>4)continue;let b=0,k=0;for(let i=0;i<6;i++)for(let j=0;j<6;j++)if(i!==j){if((x>>i&1)&&!(x>>j&1))b|=1<<k;k++;}
cut.push({x,s,b});}
const T=Object.fromEntries(cut.map(o=>[o.x,o.b])),P=[];
function gen(p){if(p.length===6){P.push(Array.from({length:64},(_,x)=>p.reduce((t,j,i)=>t|((x>>i&1)<<j),0)));return;}for(let i=0;i<6;i++)if(!p.includes(i))gen([...p,i]);}gen([]);
const total={},seen=new Set,exact=2**30-1;
function go(L,i,C,low,high,p){
 if(!L){if(C!==exact)return;
  const key=low+","+high, row=total[key]??=[0,0,0,0];row[0]++;
  let sub=0;for(let j=0;j<5;j++)if(p.reduce((s,x,k)=>k===j?s:s|T[x],0)===exact)sub++;
  if(sub)row[1]++;
  let best=Infinity;
  for(const a of P){const x=p.map(w=>a[w]).sort((a,b)=>a-b).reduce((s,w)=>64*s+w,0);if(x<best)best=x;}
  if(!seen.has(best)){seen.add(best);row[2]++;if(sub)row[3]++;}
  return;
 }
 for(let j=i;j<cut.length;j++){const a=cut[j];go(L-1,j,C|a.b,low+(a.s===2),high+(a.s===4),[...p,a.x]);}
}
go(5,0,0,0,0,[]);
console.log({total,sum:Object.values(total).reduce((s,v)=>s.map((x,i)=>x+v[i]),[0,0,0,0])});
```
