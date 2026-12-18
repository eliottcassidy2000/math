# All optimal fixed two-local Petersen banks are degree-and-multiplicity charts

The [redesigned five-flag observer](https://github.com/eliottcassidy2000/math/blob/801bbe2ba9cf9c9a5ab44d9ad169bb7f4c85e777/research/project-zeros-petersen-redesigned-local-fault-observer.md) gives the exact read counts at every target distance d≥2. The [known-erasure comparison](https://github.com/eliottcassidy2000/math/blob/4d1403a7873e28371b9c25654f15ab7ce27657b5/research/project-zeros-petersen-local-adaptive-erasure-budget.md) shows why adaptive banks can use a singleton at the five-read optimum. Here is a classification of **every** optimal fixed bank and a count of labeled banks (unordered as a list of queries, multiplicity retained). It yields a separate, exact no-reread frontier.

The ten punctured Petersen states have as their differences exactly the 30 nonempty proper subsets of the five flags. Model a pair XOR as an edge and a singleton as an edge to a fixed zero reference. A graph cut counts differing reports. For a flag pair i,j write w_ij for the multiplicity of that pair.

## Classification

1. **Even d, with or without the cap of d touches per flag.** Every optimum is a multigraph on the five flags only, with all degrees d and every w_ij≤d/2. The number of reports is 5d/2.
2. **Odd d≥3, no touch cap.** Every optimum uses pairs only. One flag has degree d+1 and four have degree d. If degrees are d_i, the exact condition is w_ij≤floor((d_i+d_j−d)/2). The number of reports is (5d+1)/2.
3. **Odd d≥3, at most d touches per flag.** Every optimum uses exactly three singleton flags, all distinct. The internal degree is d−1 at those flags and d at the other two. The exact condition is w_ij≤(d−1)/2 for every pair. The number of reports is (5d+3)/2.

Proof: every flag singleton difference forces degree at least d. At the even optimum, all touches must belong to pairs, and at the odd uncapped optimum there is at most one singleton. If there is exactly one, all flag degrees are d, so the complement of its flag has cut d−1, a contradiction. In the capped odd case, attaining the known budget gives exactly three singleton reports and every total flag degree is d. If one flag has m_i singleton copies then its complement cut has size d+3−2m_i, so m_i≤1. All size-one cuts and their complements now suffice except for size-two subsets and their 3-flag complements. In the pair-only cases they give the displayed internal multiplicity conditions directly. With three singleton reports, a pair has 0, 1 or 2 marked flags; the smaller of its two cut sizes is respectively 2d−2w, 2d−2w, or 2d−1−2w. Since d is odd, all three give the same bound on w. This tests the entire live difference set and proves sufficiency.

## Counts and physical consequences

For d=2 all twelve labeled undirected five-cycles are optimal banks, with no other five-read bank. At d=3 there are 75 minimum-read banks without the cap and 70 with the cap. In particular the capped nine-read choice is not confined to a single named K_(3,3); non-simple multigraphs are allowed when reporting sites fail independently.

| d | No cap | Cap d |
|---:|---:|---:|
| 2 | 12 | 12 |
| 3 | 75 | 70 |
| 4 | 73 | 73 |
| 5 | 510 | 580 |
| 6 | 284 | 284 |
| 7 | 1950 | 2500 |
| 8 | 835 | 835 |
| 9 | 5550 | 7700 |
| 10 | 2036 | 2036 |

If a physical query cannot be repeated, the exact fixed counts at distances 1,2,3,4,5 are **4,5,8,10,15**. At distance one, four edges on five flags forming a tree work and three cannot connect the flags (or connect them to the reference). At two through four the lower bounds above are attained by a five-cycle, K5 minus a disjoint two-edge matching, and K5 respectively. At five every flag must use each of its five possible reads, forcing all fifteen two-local masks; they are K6 including the reference and give distance five. Beyond five there is no distinct-mask bank. In particular at distance five the no-reread penalty is two reports rather than one. The extra two arise because **both** the thirteen-read uncapped and fourteen-read capped optima above need repeated pair masks.

The [pair-only fivefold append model](https://github.com/eliottcassidy2000/math/blob/47b4dcc80113f179a0d1af3d02488d71a3778885/research/erdos-petersen-fivefold-pair-only-all-distance.md) starts with physical flag reads, unlike the redesigned bank. The [Petersen linear-versus-nonlinear atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/ae0ec1fe0caf7d30f922597ca2d12154bc8db98b/abstract-concepts/project-zeros-petersen-fault-repair-linear-versus-nonlinear.md) changes the allowed query algebra; here all queries stay two-local. The [balanced Gilbreath private leaves](./weil-gilbreath-tight-reserve-balanced-private-leaf-cycle.md) similarly distinguish named pairs from copies, but require only separation from low-reserve rows, not identification of ten states. None of these read budgets constructs a shtuka or proves a run estimate for actual primes.

```js
const report=console.log;
const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);
const ans=[];
for(let d=2;d<=10;d++){let un=0,cap=0;const by=[0,0];
for(const D of d%2?[[d+1,d,d,d,d],[d-1,d-1,d-1,d,d]]:[[d,d,d,d,d]]){
 const deg=D.slice(),z=d%2&&D[0]<d, f=(h)=>{
  if(h===E.length){return +deg.every(x=>x===0);}
  const [i,j]=E[h],r=Math.min(deg[i],deg[j],z?d>>1:((D[i]+D[j]-d)>>1));let out=0;
  for(let a=0;a<=r;a++){deg[i]-=a;deg[j]-=a;let ok=true;
   for(let v=0;v<5;v++){let u=0;for(let w=h+1;w<E.length;w++){let [s,t]=E[w];if(s===v)u+=deg[t];if(t===v)u+=deg[s];}if(deg[v]>u){ok=false;break;}}
   if(ok)out+=f(h+1);deg[i]+=a;deg[j]+=a;
  }return out;
 };const n=f(0);
 if(d%2){if(z)cap=10*n;else un=5*n;}else cap=un=n;
}
ans.push([d,un,cap]);}
report(ans);
```
