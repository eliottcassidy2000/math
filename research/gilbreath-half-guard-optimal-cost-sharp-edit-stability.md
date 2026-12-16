# Sharp edit stability and concentration of the optimized half-guard cost

**Synthetic pass/fail words only.** The cost C(w) is the least total half-guard excess over the odd wall heights realizing w, not the measured cost of an arbitrary height assignment. Use the reverse reading order of the [five-state spectrum proof](https://github.com/eliottcassidy2000/math/blob/77eb2a25e4373b239c24290c3c6231e1f005e476/research/gilbreath-half-guard-optimal-cost-spectrum-by-counts.md). The comparison below neither asserts a failure on the prime wall nor supplies a prime-side upper bound.

## Exact perturbation prices

- Changing one P to F changes C by an integer in **[−1,3]**, and all five values occur. Thus optimization can make an extra failure **cheaper**, e.g. PF→FF lowers the cost from 3 to 2.
- An adjacent transposition of unlike letters changes C by **at most 2**; FFP→FPF gives +2.
- An arbitrary transposition of unlike letters changes C by **at most 4**; FFPPP→PFPPF gives +4 (the costs are 2 and 6).
- Inserting one pass changes C by **0, 1, or 2**, so insertion of a pass is monotone even though substitution by a failure is not. Inserting one F has the same sharp interval [−1,3].
- If a pass-to-failure changes and b failure-to-pass changes are made, the sharp uniform interval is [−a−3b, 3a+b]. This includes at equal counts the bound 4 per transposition.

## A one-letter certificate for arbitrary suffixes

Write T_i(w) for the cost from state i when reading a suffix w. In state order A,B,C,D,E, set
```
M = [[0,0,2,3,1],
     [1,0,3,4,2],
     [0,0,0,1,0],
     [0,0,0,0,0],
     [0,0,1,2,0]].
```
The exact meaning is M[i,j]=max_w (T_i(w)−T_j(w)). All entries are already attained by one of the three suffixes empty, P, F. For the upper bound, if a letter sends i to i′ with increment c_i, check M[i,j] ≥ c_i−c_j+M[i′,j′] for both letters. These 50 checks and the empty-suffix case prove the bound inductively for every suffix; no mixing or time cutoff is assumed. Applying the table also gives the lower bound −M[j,i]. Therefore each extreme over a future suffix after any two competing edited blocks has a witness needing only zero or one further letter.

For a P→F substitution the conditional ranges in starting states A,B,C,D,E are respectively [−1,2], [−1,3], [0,0], [−1,0], and [−1,1]. For replacing FP by PF, they are [−2,1], [−2,0], [−1,2], [0,2], and [−2,2]. The insertion bounds come from comparing a letter with the empty block. The two-edit and multi-edit inequalities add. For sharpness of the directional multi-edit bounds, the two-pass separator PP sends every state to B with zero further cost. Starting from B, the edit P→F (at the final position of the block) raises cost by 3; the edit PF→FF lowers cost by 1. Follow each block by PP, then concatenate the needed copies with either edit direction. No boundary perturbation survives the separator.

## A finite-length concentration law

For a uniformly shuffled word of f failures and p passes, put m=min(f,p). If m=0 the cost is deterministic. Otherwise,
```
Pr(|C−E C| >= u) <= 2 exp(−u²/(8m)).
```
Expose the ordered locations occupied by the minority letter, sampling without replacement. Couple two distinct options for the next location by swapping those two positions throughout the unexposed completion. Their final words differ by at most one transposition, so the two conditional means differ by at most 4. Thus each Doob martingale increment lies in a conditional interval of width at most 4; apply the conditional version of [Hoeffding's exponential bound](https://www.tandfonline.com/doi/full/10.1080/01621459.1963.10500830) over m increments. For independent, not necessarily identically distributed letters, the same proof exposes one letter at a time and gives 2 exp(−2u²/(9n)), using substitution cost at most 3 for a word of length n. These non-asymptotic bounds come from the exact edit metric; they complement rather than replace the [limiting fair-letter variance](https://github.com/eliottcassidy2000/math/blob/05c16a3b3307c150bdf8362aad723c8b107de572/research/gilbreath-half-guard-typical-ordered-pattern-cost.md). Concentration is around the mean of a synthetic distribution, not around a deterministic bound on any prime prefix.

## Archival transfers

- [Rule 30 odd-characteristic assay](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/cauchy_rule30_odd_characteristic_15_entropy_20261211.md): keep the marked phase under a local change. Here the phase is the starting automaton state; only a two-pass reset certifies additivity across edited blocks.
- [The August audit of word versus index clocks](https://github.com/eliottcassidy2000/math/blob/b045b7d1ba7f3726bb088a92e1801f109c3c8dc2/07-reflections/finite-state-harmonic-two-cubic-bouquet-observer-synthesis-20260814.md): length aggregation gives one transfer matrix, but a position edit compares two paths reading the same suffix. The paired automaton, not the marginal stationary distribution, computes its amplification.
- [Common-error certificate atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/common-error-certificate/archive-notes.md): inspect the shared witness behind two bounds. Here both altered paths are compared against exactly the same suffix, rather than optimizing separate continuations. The represented object and the proof are the five-state table, not an imported tensor claim.

## Exact replay

```js
const T=[[[1,0],[2,2]],[[1,0],[3,3]],[[0,0],[0,0]],[[4,0],[0,-1]],[[1,0],[4,1]]];
const M=[[0,0,2,3,1],[1,0,3,4,2],[0,0,0,1,0],[0,0,0,0,0],[0,0,1,2,0]];
function read(i,w){let k=0;for(const b of w){const [j,x]=T[i][+(b==="F")];i=j;k+=x;}return [i,k];}
function range(i,w,v){const [s,x]=read(i,w),[t,y]=read(i,v);return [x-y-M[t][s],x-y+M[s][t]];}
for(let i=0;i<5;i++)for(let j=0;j<5;j++){
 if(M[i][j]!==Math.max(...["","P","F"].map(w=>read(i,w)[1]-read(j,w)[1]))) throw Error("witness");
 for(let k=0;k<2;k++){
   const [s,x]=T[i][k],[t,y]=T[j][k];
   if(x-y+M[s][t]>M[i][j])throw Error("invariance");
 }
}
const ranges=["FP","PF,FP","P,","F,"].map((w,k)=>{
 const [p,q]=k?w.split(","):["F","P"];
 return T.map((_,i)=>range(i,p,q));
});
if(ranges.map(a=>[Math.min(...a.map(x=>x[0])),Math.max(...a.map(x=>x[1]))].join()).join(";")!=="-1,3;-2,2;0,2;-1,3")throw Error("edit ranges");
for(const [u,v,d] of [["PF","FF",-1],["PP","PF",3],["FFP","FPF",2],["FFPPP","PFPPF",4]])if(read(0,v)[1]-read(0,u)[1]!==d)throw Error("sharp");
```
