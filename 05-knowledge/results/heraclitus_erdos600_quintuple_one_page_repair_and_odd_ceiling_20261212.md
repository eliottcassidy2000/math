# Quintuple blowups cost 13/25 to repair, and the odd arithmetic ceiling is strict

2026-12-12. **PROVED + FINITE-EXACT.** Extends [Hardy's triple and quadruple one-page repair](https://github.com/eliottcassidy2000/math/commit/3dcecf7d7d3805a021261ae9b50d1b78ae00d38d). A one-page graph has exactly one triangle through every edge. Deleting edges only from its s-fold independent blowup decomposes into separate one-page subgraphs of K_(s,s,s): the base triangles partition base edges, and any triangle in the blown-up graph projects to one of those base triangles. If t_s is the largest feasible local triangle count, the retained fraction is t_s/s².

The result at s=5 is t_5=12, hence **13/25 of all edges must be deleted**, sharply, for any nonempty one-page base graph. For every odd s≥5 the general arithmetic upper bound s(s+1)/2 is unattainable. Neither assertion is about rewiring or about #600 extremizers.

## Odd equality forces a divisibility contradiction

Write s=2k−1. If t_s=sk, equality in the adjacent-neighborhood count and sum-of-squares bound forces each vertex to have exactly k neighbors in each other part and exactly one common neighbor across any edge. For a vertex a in part A let M_a be its missing-neighbor set in C; define M_b similarly in B. All such sets have size k−1. If ab is an edge, the k-neighborhoods in C have precisely one common member, so their union is all of C and M_a∩M_b is empty.

For a fixed a, summing |M_a∩M_b| over B gives (k−1)², since every vertex of C is missing exactly k−1 neighbors in B. The k neighbors of a contribute zero, and there are only k−1 remaining vertices b, each contributing at most k−1. Therefore every nonneighbor has M_b=M_a. Conversely if the sets are equal then ab is not an edge when k>1. Applying the same reasoning with A and B interchanged shows every realized type M occurs exactly k−1 times on each side. Thus k−1 divides 2k−1, impossible for k>2.

## Exact five-vertex-per-part search

Let A and B be the two lists of subsets of C giving the retained AC and BC neighborhoods. The lists have equal column sums: at every c the AC edges must pair with the BC edges into triangles. For each c, build a bipartite graph on its A and B neighbors, allowing ab iff |A_a∩B_b|=1. The necessary and sufficient condition is a perfect matching in every such graph. In one direction the triangles supply the matchings; in the other the selected AB edges cannot be shared by two c (their intersection is a singleton) and cannot create an extra triangle. Every AC and BC edge is covered by its matching.

Sort the degrees of C simultaneously, and within each side sort the neighborhood bitmasks. Let S(X) denote the sum of squared degrees of a side. The neighborhood bound gives S(X)+S(Y)≤6t on each of the three sides' joins; it is only a filter. Enumerating all sorted bitmask lists with those filters gives:

| t | lists | matched-column pairs passing all filters | feasible |
|---|---:|---:|---|
| 14 | 738 | 88,930 | no |
| 13 | 1,899 | 363,528 | no |

The odd argument excludes 15. A 12-triangle witness, listed as (a,b,c), is
```
(1,2,0) (0,1,0) (2,0,1) (0,3,1) (1,3,2) (2,1,2)
(1,4,3) (3,0,3) (4,1,3) (2,4,4) (3,2,4) (4,3,4)
```
Its A and B masks are respectively [3,13,22,24,24] and [10,13,17,22,24]. The witness verifies by the same matching rule.

### Standalone exact replay (JavaScript)

```js
const s=5, pc=Array.from({length:32},(_,i)=>i.toString(2).replaceAll("0","").length);
function check(A,B) {
  for(let c=0;c<5;c++){
    const b=B.map((x,i)=>x>>c&1 ? i : -1).filter(i=>i>=0);
    const a=A.filter(x=>x>>c&1).map(x=>b.filter(i=>pc[x&B[i]]===1))
      .sort((x,y)=>x.length-y.length);
    if(a.length!==b.length) return false;
    function go(i,used) {return i===a.length ||
      a[i].some(j=>!(used>>j&1)&&go(i+1,used|1<<j));}
    if(!go(0,0)) return false;
  }
  return true;
}
for(const [t,expectedLists,expectedPairs] of [[14,738,88930],[13,1899,363528]]){
  const groups=new Map; let n=0,p=0;
  function gen(rows,col,t0,S,lo){
    if(rows.length===s){
      if(t0!==t || col.some((x,i)=>i&&x<col[i-1]) || S+col.reduce((a,b)=>a+b*b,0)>6*t) return;
      const key=col.join(""), g=groups.get(key)||[];
      g.push({rows,S}); groups.set(key,g); n++; return;
    }
    for(let x=lo;x<32;x++) {
      const T=t0+pc[x];
      if(T>t || T+(s-rows.length-1)*s<t) continue;
      gen([...rows,x],col.map((v,i)=>v+(x>>i&1)),T,S+pc[x]**2,x);
    }
  }
  gen([],Array(s).fill(0),0,0,0);
  for(const rows of groups.values())for(let i=0;i<rows.length;i++)for(let j=i;j<rows.length;j++){
    const a=rows[i],b=rows[j];
    if(a.S+b.S>6*t)continue; p++;
    if(check(a.rows,b.rows))throw Error("unexpected match at "+t);
  }
  if(n!==expectedLists || p!==expectedPairs) throw Error("census mismatch");
}
if(!check([3,13,22,24,24],[10,13,17,22,24]))throw Error("missing t=12 witness");
```
