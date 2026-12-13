# Erdős #600: exact two-root spoke repair with outside witnesses

[Shared-helper shields](https://github.com/eliottcassidy2000/math/commit/60373b7a366009fc430665f2b7d02bf2f24d43b4) can be repaired by deranging a repeated witness signature. In an arbitrary one-page graph a two-root version does not require identical signatures, and its possible overlaps have a closed-form price. The result is exact for the specified spoke menu, not for general edits in #600.

Let u,v be nonadjacent roots. Let C=N(u)∩N(v). Since each edge has exactly one page, the link of each root is an induced matching. For x∈C let b_x be its partner in the link of u, and a_x its partner in the link of v. The tips b_x lie in B=N(u)\N(v), and the tips a_x in A=N(v)\N(u): otherwise an edge of the link would have two old pages. Each list of tips is independent. All tips within a list are distinct, and the two lists are disjoint. The proposed new spokes are u a_x and v b_x.

The old common neighbors of u,a_x are exactly x plus the neighbors of a_x in B. Indeed N(v) contains only its matched partner x adjacent to a_x. Symmetrically, the extra old witnesses for v b_x are its neighbors in A. Call a candidate clean if it has no extra witness, single-extra if it has exactly one, and discard all other candidates. Group the single-extra candidates by their extra witness separately in each direction.

**Exact maximum.** The optimum is

    (number of clean candidates) + (number of nonempty extra-witness groups)
       − (number of reciprocal eligible conflicts).

A reciprocal conflict occurs when u a_x has unique extra witness b_y and v b_y has unique extra witness a_x. Each such pair represents two singleton groups, and different reciprocal conflicts have disjoint groups. This last clause is automatic: if two a-tips in one group both touch b_y then v b_y already has at least three old witnesses and is not eligible.

## Why no higher-order constraint survives

No triangle can use two of the proposed edges: each star has independent tips, and the two stars have disjoint endpoint sets. Consequently the pages on each inserted edge are completely determined by its old witnesses. Each eligible spoke charges its two primary old edges, and if single-extra, its two extra old edges. Primary root–C edges are distinct within each direction; primary tip–C edges are also distinct. Extra root–outside edges are distinct except within a group, so at most one per group can be selected. The remaining charge is the cross edge a_x b, with endpoints in A and B. In the same direction these edges are distinct (their a_x differs); in opposite directions the same edge can be charged twice only by the reciprocal pair in the statement. The old edge then would gain two pages. There are no other interactions because the roots, shared neighborhood, and two exclusive neighborhoods are disjoint categories. Therefore add every clean spoke, choose one per group, and omit one from each reciprocal pair. This is both necessary and sufficient.

The formula can be evaluated without deciding any matching or flow problem once the eligible spoke list is given. It permits external witnesses outside the displayed private-tip panels: they enter only through the actual common-neighbor lists. In a bounded-gap host the sum of these independent capacities is at most the gap. For example if all extras are absent the two roots gain 2|C|, whereas outside the low-codegree cover each surviving candidate has at least two extras and this menu is empty. The [high-codegree panels and cleared tips](https://github.com/eliottcassidy2000/each-problem/commit/5de1c70eca4f86bb848b0793ec07c7e4f2a7e193) do not by themselves give a positive eligible count.

## Sharp reciprocal example

Take roots u,v, common vertices x,y, and four tips a_x,a_y,b_x,b_y with old triangles u x b_x, u y b_y, v x a_x, v y a_y. Add the old cross edge a_x b_y with a new private tip z. This is still one-page: x≠y, so the cross edge does not close a triangle with a shared common vertex. There are two clean spokes and two single-extra spokes in reciprocal conflict. The exact maximum is three. The guard obstruction is different from a triangle of matching conflicts: the candidates share two roots, and the only unmatched loss is a shared **old edge** between exclusive tips.

```js
const T=[[0,2,6],[0,3,7],[1,2,4],[1,3,5],[4,7,8]];
const e=(a,b)=>[Math.min(a,b),Math.max(a,b)].join(",");
const O=new Set(T.flatMap(([a,b,c])=>[e(a,b),e(b,c),e(c,a)]));
const S=[[0,4],[0,5],[1,6],[1,7]];
let best=0,ways=0;
for(let m=0;m<16;m++){
 const E=new Set(O);
 for(let i=0;i<4;i++)if(m>>i&1)E.add(e(...S[i]));
 let ok=true;
 for(const edge of E){
  const [a,b]=edge.split(",").map(Number);let pages=0;
  for(let w=0;w<9;w++)pages+=+(E.has(e(a,w))&&E.has(e(b,w)));
  if(pages<1||pages>2)ok=false;
 }
 if(ok){const n=E.size-O.size;if(n>best){best=n;ways=0}if(n===best)ways++;}
}
if(best!==3||ways!==2)throw Error("reciprocal conflict");
```

The next unresolved step is to retire pages when most candidate spokes have at least two extra witnesses, or find a different menu not using these spokes. This is not an all-order gap result.
