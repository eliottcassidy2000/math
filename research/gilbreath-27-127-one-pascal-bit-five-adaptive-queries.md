# Five adaptive additions are optimal for one Pascal bit in the 27/127 bank

Keep the original width-27 and width-127 interval report bank on N=151 overlap cells, with at most one arbitrary wrong report. The exact worst-case number of **additional adaptive queries for the scalar Pascal sum mod 2 is five**. Compare [nine for the full row](https://github.com/eliottcassidy2000/math/blob/9b834a06c1da72f9535259ffb0eaeac0559767cd/research/gilbreath-27-127-cutoff-one-wrong-report-adaptive-optimum.md) and [seven for every palindromic target](https://github.com/eliottcassidy2000/math/blob/14ee126380004e5ab6019bc3a3500011f96774fe/research/ramanujan_gilbreath_27_127_exact_adaptive_palindromic_repair.md).

The prefix charges are C(151,j) mod 2, by Pascal addition. The two original paths have respectively 20 and 12 charged vertices; each has total charge zero. Close the 20-charge path first. If its cycle shows a nonzero odd discrepancy, the [cyclic target lemma](https://github.com/eliottcassidy2000/math/blob/4096821950ef23172fdbb33ca0e4fb2e85e77508/research/gilbreath-adaptive-single-pascal-bit-series-class.md) finishes in four probes; the other path is clean. If the first cycle is clean, close the second path, where an odd discrepancy costs at most three more probes. An even nonzero discrepancy has no effect on this bit and identifies that the error was already spent. No cross-component offset is needed.

## Four-query lower bound, even with arbitrary cross-path intervals

Follow the all-zero report transcript. At every stage contract each maximal bridgeless block (isolated vertices included). Modulo two each contracted node is charged by the sum of its member charges. The potential is the number of charged nodes: initially 32. Every original connected component has total zero and that remains true after any merge. A successful final graph must have potential zero. Otherwise some bridge cuts off odd charge, and shifting that shore's prefix values gives another target value while changing just the one bridge report.

The first cross-path query is a bridge and spends a step without decreasing this potential. Any cycle-closing query contracts a bridge path. If the path has L charged nodes, potential decreases by at most L. For a first nonzero syndrome at that query, the usual one-error candidates are each bridge on the path or the new answer itself. Their cyclic target labels change at a path node iff that node plus all its off-path subtrees carries odd charge. Write R for their change count. At most B such nodes have any off-path subtree, giving L≤R+B. Before the cross-path query, B≤2 because the quotient components are paths. Afterwards B≤4: connecting two paths creates a tree with at most four leaves and path contractions never add leaves. Every off-path subtree contains an original leaf of the quotient tree.

The cyclic lemma's counting lower bound applies to the first nonzero transcript as-is: choose a discrepancy of one, so the target changes occur exactly at odd buckets; every future interval sees a cyclic arc of candidate positions. In the still-disconnected case choose fixed zero values in the untouched component for the lower-bound witnesses; a cross-query then compares one path indicator to a fixed value, which is still an arc test. With 4−r queries left after addition r, necessarily R≤2(2^(4−r)−1). The four positions can therefore pay at most 14,6,2,0 in R. Add the boundary allowances as above. With no cross query the total decrease is at most 30. If the first cross is at step 1,2,3,4, the respective bounds are 20,26,28,28. All are less than 32. Thus the initial bit cannot be certified with four additions, even though the full row need not be identified.

The input model is unrestricted overlap registers; this is not an actual-prime counterexample or a bound on the wall.

```js
const N=151,p=Array.from({length:N+1},(_,j)=>j),f=x=>p[x]===x?x:p[x]=f(p[x]);
for(const w of [27,127])for(let j=0;j+w<=N;j++)p[f(j+w)]=f(j);
const c={};
for(let j=0;j<=N;j++)if((j&N)===j)c[f(j)]=(c[f(j)]||0)+1;
if(JSON.stringify(Object.values(c).sort((a,b)=>a-b))!=="[12,20]")throw Error(c);
const bounds=[];
for(let cross=0;cross<=4;cross++){
 let cap=0;for(let r=1;r<=4;r++)if(r!==cross){cap+=(1<<(5-r))-2;cap+=(!cross||r<cross)?2:4;}
 bounds.push(cap);
}
if(Math.max(...bounds)!==30)throw Error(bounds);

```
