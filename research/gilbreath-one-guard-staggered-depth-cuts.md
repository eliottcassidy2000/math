# Exact fault cuts for staggered-depth Gilbreath guard reads

Apply the [one half-unit guard](https://github.com/eliottcassidy2000/math/blob/a8eb19d233ab7b53a7991ded7e00064c6bd4a4c9/research/gilbreath-single-fractional-guard-mass-decoder.md) to a tape with first entry 1 and all other entries even. This takes the [endpoint cut idea](https://github.com/eliottcassidy2000/math/blob/4767d2729512ee10645c81305daf3ce01a0615c8/research/gilbreath-staggered-loss-endpoint-graph.md) in a different direction: report edges join different *depths*, rather than two addresses in the same row.

Let M_t be the mass of the twice-scaled unguarded tape, G_t the mass of the same tape with a 1 prepended, and g_t=G_t−M_t. Keep the n+1 depths 0,…,n of a tape of length n. The guard obeys g_0=g_1=1 and g_(t+1)=|g_t−2w_t|, where w_t is the leftmost height. The heights are all odd. One report, on any oriented pair of depths, is the staggered difference
```
(G_j−G_i)−(M_j−M_i)=g_j−g_i.
```
Treat reports as edges of a multigraph, contract the two known depths 0 and 1 to a single root, and let λ be the smallest cut separating the root from at least one remaining depth. Treat a disconnected graph as λ=0. If n=1 there is nothing to infer.

**The exact threshold for recovering the whole wall, or merely certifying that it stayed 1, is 2e+s<λ**, where e reports can be wrong and s erased. A particular wall height w_t, t≥1, has the same criterion with λ replaced by the smaller of the root-to-t and root-to-(t+1) cut sizes, using infinity for the root itself.

## Sufficiency

Two consistent tapes with different answers must have different guards at some depth (for a particular height, at one of its two adjacent depths), because the two adjacent guard values and odd parity determine the height uniquely. The two guard vectors agree at the root. The cut of their disagreement set consists of changed edge reports, so two different answers have report strings differing in at least λ coordinates (or the marked minimum cut for a particular height). No two such reports can agree with the observations after at most e errors and s erasures if 2e+s<λ. An explicit decoder obtains each required guard by taking the majority of the surviving signed path sums on λ edge-disjoint paths to the root and adding 1. At most s paths are lost and at most e remaining paths corrupted.

## Sharpness within the actual tape dynamics

Take a minimizing cut, with shore C not containing the root. The baseline has g_t=1 everywhere. On the alternate take g_t=5 on C and 1 elsewhere. This is *not* just an independent-coordinate counterexample. Each transition 1→1, 1↔5, or 5→5 is realized by a positive odd wall height respectively 1, 3, or 5. For any prescribed positive odd boundary values beginning in 1, inductively construct the shorter child row with the desired remaining boundary values, then start a parent at its prescribed first entry and integrate the child row using positive signs, x_(i+1)=x_i+child_i. The first child entry is odd and later ones even, so the resulting parent has an odd first entry and positive even entries thereafter. This gives a genuine nonnegative gap tape, although not necessarily consecutive primes.

Thus the report strings differ on exactly the cut. At a marked height, choose a minimum cut with at least one of its adjacent depths on C, so that its alternate value is 3 or 5 instead of 1. Erase up to s cut reports and split the rest into at most e substitutions relative to either tape when λ≤2e+s. That makes the outcomes indistinguishable. In particular, restricting reports to consecutive-depth differences gives a path and cannot correct even one erroneous report; skip-depth reports buy exactly the edge cut they create.

## Replay

```js
let tests=0;
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
for(let n=2;n<=12;n++)for(let bits=0;bits<(1<<(n-1));bits++){
  const g=Array.from({length:n+1},(_,t)=>t>=2&&((bits>>(t-2))&1)?5:1);
  const w=g.slice(1).map((h,t)=>h===g[t]?h:3);
  let a=[];
  for(let t=n-1;t>=0;t--){
    let p=[w[t]];
    for(const x of a)p.push(p.at(-1)+x);
    a=p;
  }
  if(a[0]!==1||a.slice(1).some(x=>x%2))throw Error("anchor");
  let s=a.map(x=>2*x),p=[1,...s];
  const mass=a=>a.reduce((x,y)=>x+y,0);
  for(let t=0;t<=n;t++){
    if(mass(p)-mass(s)!==g[t])throw Error("guard");
    p=D(p);s=D(s);
  }
  tests++;
}
if(tests!==4094)throw Error(tests);
```

This is a report-design and observability result for a supplied tape. It does not bound the guard on the actual primes.
