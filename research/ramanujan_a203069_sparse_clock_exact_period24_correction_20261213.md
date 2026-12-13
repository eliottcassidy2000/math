# Exact period-24 correction for the sparsest A203069 obstruction clock

For S={0,1,3,6,7,10,12,13,15,18,21}, let c(n) be the least number of translates of S that cover Z/n. For **every n≥89**,
[
c(n)=\lceil n/8\rceil+\mathbf 1_{n\bmod24\in\{7,14,15\}}.
]
The correction has least eventual period 24. In particular for prime clocks p≥89 **the one-extra-start case is exactly p≡7 mod 24**. Minimum covers are automatically deletion-minimal. This concerns one obstruction clock, not the densest deletion-minimal cover or the existence of actual prime clusters.

## Lift the zero-cost graph to record the missing residue

Use [Hadamard's exact 1/8 certificate](https://github.com/eliottcassidy2000/math/commit/4388612922a6d5f78e27480bb5b5e3c2bcec4b7f). The 21-bit coverage graph sends a state u to its shift with appended bit x when the new site is covered. The potential d makes the edge slack s=8x−1+d(u)−d(v) nonnegative. A length-n closed walk with k appended ones has total slack e=8k−n by telescoping. The equality graph has three cyclic SCCs: one 8-cycle and two components all of whose closed lengths are multiples of 24. Choose their representatives 8224, 34, 1 respectively. Each representative carries a zero-cost 24-loop (three laps for the 8-cycle).

For each representative, explore all paths of slack ≤11. The search state comprises the current vertex, cumulative slack e, and the number k of appended ones mod 3. At a return these give length n≡8k−e mod24. This label distinguishes lengths with the same residue mod8 but different mod24. For reachability one witness length per labeled state suffices, since future transitions depend on that state alone and all its path lengths agree mod24. Exploring buckets in increasing slack also closes the zero-cost transitions within a bucket. The minimum return slacks, in residues 0 to 23, are

```
0 7 6 5 4 3 2 9    0 7 6 5 4 3 10 9    0 7 6 5 4 3 2 1
```

Every entry has a witness length at most 83. Inserting 24-loops gives all longer lengths in that class and leaves slack unchanged. This proves the upper bound.

## Why a long cheaper cover cannot avoid the representatives

For an exceptional residue class, a cover with k=ceil(n/8) would have e=1 or 2. If it visits a cyclic SCC in the zero-slack graph, rotate it at that visit. Go from the representative of that SCC to the visited vertex along zero-slack edges and back after the walk. The added length is a multiple of 24 in either of the 24-period components. In the 8-period component, add further 8-laps as needed to make the total added length a multiple of 24. This would yield a return with the same e and length residue, contrary to the computed table.

Deleting the 80 cyclic vertices from the tight graph gives a DAG of longest path length **43 edges**, verified by topological dynamic programming. A positive-slack closed walk avoiding those vertices has at most e positive-slack edges. Between them each zero-slack run has length at most 43, so n≤44e≤88. This excludes the remaining case for n≥89. The ceiling lower bound applies directly in every nonexceptional class.

The older [Collatz mean-payoff archive](https://github.com/eliottcassidy2000/math/blob/0e0301490cc82d95c67978cd2e35158ef4a90f84/01-canon/theorems/THM-4486-min-max-cycle-density-game.md) uses integer potentials for exact cycle-mean bounds. Here the cycle-mean part only returns the slope; zero-slack components and the extra residue coordinate are what determine the next term. This is a one-player finite cover graph, not an integral Collatz orbit. [Karp's original note](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1977/Archive/ERL-m-77-47.pdf) optimizes mean weight by strongly connected components; the additional computation here prices departures from the minimum-mean components.

## Exact replay

Run the complete Node.js replay in the [equality-graph certificate](https://github.com/eliottcassidy2000/math/commit/4388612922a6d5f78e27480bb5b5e3c2bcec4b7f), then append this code in the same file. Its first step independently checks that the tight graph outside the certified cyclic SCCs is acyclic and finds its longest path. The second step computes all return slacks needed above.

```js

const omit=new Uint8Array(N),indeg=new Uint8Array(N),q=new Int32Array(N),height=new Uint32Array(N);
for(const s of cyc)for(const u of s)omit[u]=1;
for(let u=0;u<N;u++)if(!omit[u])for(let x=0;x<2;x++)if(good(u,x)&&!omit[out(u,x)])indeg[out(u,x)]++;
let front=0,back=0,Lmax=0;
for(let u=0;u<N;u++)if(!omit[u]&&!indeg[u])q[back++]=u;
while(front<back){
 const u=q[front++];Lmax=Math.max(Lmax,height[u]);
 for(let x=0;x<2;x++)if(good(u,x)){const v=out(u,x);if(omit[v])continue;
  height[v]=Math.max(height[v],height[u]+1);if(!--indeg[v])q[back++]=v;}
}
if(Lmax!==43||back!==N-80)throw Error('bad tight DAG');
const budget=11,best=Array(24).fill(null);
for(const root of [1,34,8224]){
  const D=Array.from({length:budget+1},()=>new Map());D[0].set(3*root,0);
  for(let e=0;e<=budget;e++)for(const [z,len] of D[e]){
    const u=Math.floor(z/3),k=z%3;
    if(u===root){
      const r=((8*k-e)%24+24)%24;
      if(!best[r]||e<best[r][0]||(e===best[r][0]&&len<best[r][1]))best[r]=[e,len];
    }
    for(let x=(u&mask)?0:1;x<=1;x++){
      const v=out(u,x),slack=8*x-1+d[u]-d[v],c=e+slack;
      if(slack<0)throw Error("bad potential");
      if(c<=budget){
        const w=3*v+(k+x)%3;
        if(!D[c].has(w))D[c].set(w,len+1);
      }
    }
  }
}
const target=[0,7,6,5,4,3,2,9,0,7,6,5,4,3,10,9,0,7,6,5,4,3,2,1];
if(JSON.stringify(best.map(x=>x?.[0]))!==JSON.stringify(target)||best.some(x=>x[1]>83))
  throw Error("wrong cost table or splice length");
console.log({Lmax,best});

```
