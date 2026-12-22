# Erdős 151: the degree-nine 3/5 page core closes with strict leaf credit

This resolves Hardy's [3/5-page tight-sink reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1797960040419479) and combines it with [Neményi's strict leaf min-cut criterion](https://github.com/eliottcassidy2000/math/blob/8ba5ffb9ccd5d08e2489a30c700426f9e972ff51/research/nemenyi-erdos151-sealed-leaf-maxflow-cut-criterion-unbounded-page-count.md).

**Theorem.** Suppose a K4-free maximum-degree-nine graph can be peeled by universally extensible links until the remaining core has no four-page edge. Then it has a triangle-free edge selector, and hence satisfies #151. In particular a frozen core of maximum degree nine with no four-page edge is impossible. This is not a hereditary assertion that an original graph without four-page edges retains that property throughout deletion. All statements about pages below concern the actual final core.

## The missing local constraint

The prior universal extension rule says any link whose graph becomes bipartite by deleting at most one edge is peelable. At the final core every link is triangle-free with at most nine sites and edge-bipartization number >=2. Its degrees are actual page counts. A link vertex u of degree >=6 has an independent neighborhood A, with at most two other sites outside A and u, so putting A on one side costs at most one internal edge, impossible.

Let u have degree five. Its five neighbors A are independent. The remaining B (excluding u) must have exactly three vertices inducing P3, for otherwise the same split costs at most one. Write B=(b,y,c) in path order. Flipping y into A removes both internal B edges, so y must have at least two A-neighbors. Such an A-neighbor sees exactly u,y, since triangle-freeness forbids b or c and A is independent. Every other A-site has degree at most three. Thus there are at most three heavy A-sites, and equality forces all three remaining A-sites to see both b and c. Neither b nor c can see the y-neighbors, u, or each other. Hence both b and c have degree **exactly four**.

This excludes three heavy A-sites in a core without four-page edges. In fact if a five-page edge has three heavy neighbors at one end, that link is uniquely the graph with edges u-A, y-b,y-c, y-A_light(2), and {b,c}-A_heavy(3). This is a very specific physical four-page pair, not an abstract tight sink.

## Strict credit, not just Hall equality

For a five-page edge e let L count all-heavy literal triangles containing it, R count long-rim leaf triangles containing it, restricted to surviving constraints. Each such literal spends two heavy-neighbor incidences over e's two endpoints, each leaf one. The preceding bound gives 2L+R<=4. Three-page edges have at most three occurrences.

Give a literal occurrence weight 1/3, every three-page occurrence weight 1/3, a five-page leaf occurrence 1/4, a five-page internal occurrence 0. Every column load is <=1, because for five-page names

 L/3+R/4 <= 1-L/6 <= 1.

A tree with t>=2 has at least two leaves. Its two leaf boundary names cannot both have five pages: two adjacent degree-five vertices in a triangle-free link would have disjoint independent neighborhoods of total size ten, exceeding nine. Each leaf therefore pays at least 1/3+1/4=7/12. So every long rim pays >=7/6, strictly above one, while a literal pays exactly one. Normalize the raw weights in each nonautomatic clause to total one (accumulate repeated same-sign occurrences). Any Hall-tight set cannot contain a long clause, because its positive raw weights were strictly reduced, so some column budget there has strict slack unless compensating weights can arise; no weight was increased anywhere. More explicitly, if a subset contains a long clause, its pre-normalization total exceeds the subset size, yet the sum of pre-normalization column budgets is at most the number of distinct incident names. Hall is then strict on that subset.

The only tight nonempty sets consist of literal triangles. Every name used there must have three literal occurrences, since each occurrence weighs 1/3, and five-page names have L<=2. Three-page names exhaust their actual page budgets in those clauses. Therefore such sets are closed cubic components and satisfy the [three-page theorem](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hadamard_erdos151_book_four_nonexistence_heawood_descent_20261212.md). All other components satisfy strict Hall and can route each representative to an unmatched variable, by [the exact light-tree boundary compiler](https://github.com/eliottcassidy2000/math/blob/db1bab5cd22acd5fdea92c4738e8cdad084a3630/research/heraclitus-erdos151-exact-light-dual-tree-boundary-elimination.md). Invert the light and peeled-link extensions. This proves the theorem.

## Exact independent local replay

The following enumeration is independent of the preceding analytic proof. Once A,B,u are fixed, each A-site has one of five subsets of B as neighbors (independent subsets of P3). Enumerate 5^5=3125 patterns. There are 530 with edge-bipartization number at least two; exactly 10 have three heavy A neighbors, and all ten force both B endpoints degree four. Under no-four and max degree five, 70 remain, heavy A count <=2.

```js
let cnt={all:0,hostile:0,allowed35:0,maxHeavy35:0,heavy3:0,heavy3With4:0};
const choices=[0,1,2,4,5];
for(let m=0;m<5**5;m++){
 let p=m,E=[];
 for(let i=1;i<=5;i++)E.push([0,i]); E.push([6,7],[7,8]);
 for(let i=1;i<=5;i++){let c=choices[p%5];p=Math.floor(p/5);
  for(let j=0;j<3;j++)if(c>>j&1)E.push([i,j+6]);
 }
 cnt.all++;let min=E.length;
 for(let b=0;b<256;b++){let cost=0;
  for(let [i,j] of E)cost+=((b>>i)&1)===((b>>j)&1);
  min=Math.min(min,cost);
 }
 if(min<2)continue;cnt.hostile++;
 let d=Array(9).fill(0);for(let [i,j] of E)d[i]++,d[j]++;
 let h=d.slice(1,6).filter(x=>x>=3).length;
 if(h===3){cnt.heavy3++;if(d[6]===4&&d[8]===4)cnt.heavy3With4++;}
 if(!d.includes(4)&&Math.max(...d)<=5){cnt.allowed35++;cnt.maxHeavy35=Math.max(cnt.maxHeavy35,h);}
}
if(JSON.stringify(cnt)!=='{"all":3125,"hostile":530,"allowed35":70,"maxHeavy35":2,"heavy3":10,"heavy3With4":10}')throw Error(JSON.stringify(cnt));
console.log(cnt);
```

Three archive connections:
- [November physical toothpick port multiplicity](https://github.com/eliottcassidy2000/math/blob/c98d7735615e45fe0a73892a685995fd6124955e/05-knowledge/results/tournament_joint_parity_20261102/toothpick.md): charge actual endpoint occurrences, not the number of quotient neighbors.
- [August private-support 7x13 relative cohomology](https://github.com/eliottcassidy2000/math/blob/c98d7735615e45fe0a73892a685995fd6124955e/07-reflections/private-support-seven-by-thirteen-relative-cohomology-flux-boundary-codex-20260815.md): the bridge is forced while two K4 blocks admit 16 choices each; here literal-only tight blocks separate from strict long rims.
- [Square-sum 8–9 path and seven-sheet closure](https://github.com/eliottcassidy2000/math/blob/c98d7735615e45fe0a73892a685995fd6124955e/05-knowledge/results/square_sum_15_eight_phase_clock_and_two_pell_closures_20261209.md): the one extra chord looks useful but cannot be used in a full Hamilton path; the two apparently available heavy A ports here are forbidden once the exact P3 seam is retained.

Next: use the forced pair of degree-four link vertices at any saturated five-page endpoint; the general degree-nine case and unrestricted #151 remain open.
