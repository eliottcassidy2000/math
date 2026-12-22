# Heterogeneous Cartesian shore banks: exact offline transversal and sharp online gap

This extends [the equal-shore law](https://github.com/eliottcassidy2000/math/blob/b25d6bba86b43da3a1eac661bcbc65c4eea144f3/research/weil-cartesian-shore-multicover-online-offline-all-erasure-budgets.md) and [the heterogeneous online knapsack](https://github.com/eliottcassidy2000/math/blob/40cddadce80bc2a91a6dc72f6a31588d5257e404/research/riemann-cartesian-heterogeneous-shores-online-covering-knapsack.md). We independently recover the latter and give an exact offline characterization and a sharp universal *fee-ratio* comparison, including nonuniform fees/capacities.

Shore i has k_i reader names and every register selects d_i of them, 1<=d_i<=k_i. Put c_i=k_i-d_i and d_min=min d_i. Target r-fold cover with e physical erasures, r+e<=sum d_i. The minimum achieved coverage after s_i successful readers is sum_i max(0,s_i-c_i), since every Cartesian choice of named d_i-subsets is present.

Define F(B)=min{sum_(i in I)c_i : sum_(i in I)d_i>=B}. Then the live success budget is r+F(r+e). Upper: choose a minimizing shore set and exhaust its shores until the rth positive contribution. Each exhausted shore costs at most its fee plus actual contribution, and the total surviving capacity of the chosen set is >=r. Lower: when a new shore has paid c_i successes, cap its useful contribution at u_i=min(d_i, max(0,r-1-U)), where U is the sum of prior assigned caps. If assigning a cap would use more than the remaining erasure budget, cap instead as low as the remaining budget permits. All later attempted names beyond c_i+u_i are erased, reserving at most d_i-u_i erasures; before the sum of activated nominal capacities reaches r+e, the assigned caps have total <=r-1 and cumulative reservations <=e. A zero-fee shore is treated as activated when its first name is attempted. Thus a successful cover must activate a set of nominal capacity >=r+e, paying at least F(r+e), in addition to the r useful successes. This lower bound applies even with arbitrary interleaving or abandoning a partially paid shore. This independently confirms the heterogeneous result.

## Exact offline transversal (no symmetry of deletion loads assumed)

For a known erased-name vector a_i, clip a_i at d_i, since further deletion cannot reduce that shore's contribution. Its capacity is p_i=d_i-a_i. Offline success cost is r+min{sum_(i in I)c_i: sum_(i in I)p_i>=r}; partial use of the last chosen shore avoids paying an extra useful success. Worst over deletions is r+B_off. To characterize B_off exactly, for each fee threshold B consider every shore subset I with sum c_i<=B and nominal d(I)>=r. Call this family F_B. Define the integer multitransversal cost
```
E(B)=min sum a_i
 subject to 0<=a_i<=d_i integer,
              sum_(i in I) a_i >= d(I)-r+1   for every I in F_B.
```
A deletion defeats every cover at fee<=B iff it satisfies these inequalities (subsets already below r need no test). Hence B_off is precisely the least integer B for which E(B)>e, with the usual convention E=0 if F_B empty and E=+infty if impossible. Equivalently E(B) is total nominal capacity minus the largest surviving capacity of any integer vector p_i<=d_i for which every fee-B subset has capacity <=r-1. This is a weighted transversal/robust packing problem, not a replacement by the most balanced deletion vector unless costs/capacities actually have the necessary symmetry.

## Sharp comparison between online and offline activation fees

For every such bank,
```
 B_off <= F(r+e) <= (1+ceil(e/d_min)) B_off.
```
The left inequality follows by using any shore set with nominal capacity>=r+e offline, under any e deletions. The right inequality is constructive and needs no LP rounding: start with any offline cover fee<=B_off for no deletions, and call its shore set I. If d(I)<r+e, choose an erased vector supported on I of total d(I)-r+1<=e, leaving I with capacity r-1. By definition another offline fee<=B_off cover J survives this deletion scenario. It must contain a shore not in I. Add all of J to I. The union fee increases by at most B_off and its nominal capacity increases by at least d_min. Repeat at most ceil(e/d_min) times because the starting capacity is at least r. The resulting set is an online-safe cover. In particular the more general bound e+1 holds even with arbitrary d_i and zero fees (if B_off=0, online fee is also zero).

This factor is globally sharp for every d_min=d and erasure allowance e: use equal d_i=d, target r=d, q>=e+1 shores, identical positive fee c. There is always one untouched shore, so B_off=c. Online F(d+e)=c ceil((d+e)/d)=(1+ceil(e/d))c. In success-cost terms the ratio approaches the sharp fee factor as c tends to infinity. For the mixed-tuple model one adds the same e+t to both post-cover success budgets, with r=t+1 and degree feasibility sum d_i>=2t+e+1. The gap is about activation fees, not raw rank or the extra correction charge.

The union proof also yields a finite **offline-to-online conversion algorithm**: at most 1+ceil(e/d_min) adversarial offline oracle calls, choosing a deletion vector that just defeats the union so far. It is distinct from actually committing to successive online choices without knowing what will be erased. The union is a fixed knapsack cover prepared from hypothetical offline witnesses.

## Replay

700 heterogeneous parameter cases (195,059 exact live support-game states) checked with arbitrary physical query interleavings and adversarial erasure timing; all match the online knapsack formula. For each also enumerated all clipped offline deletion vectors and verified the comparison inequality.

```js
function live(c,d,r,e){
 let k=c.map((x,i)=>x+d[i]),n=c.length,mem=new Map,s=Array(n).fill(0),a=Array(n).fill(0);
 function go(){let v=s.reduce((z,x,i)=>z+Math.max(0,x-c[i]),0);if(v>=r)return s.reduce((z,x)=>z+x,0);
  let key=s.join(",")+"|"+a.join(",");if(mem.has(key))return mem.get(key);
  let best=Infinity,aa=a.reduce((z,x)=>z+x,0);
  for(let i=0;i<n;i++)if(s[i]+a[i]<k[i]){s[i]++;let z=go();s[i]--;if(aa<e){a[i]++;z=Math.max(z,go());a[i]--}best=Math.min(best,z)}
  mem.set(key,best);return best
 }return [go(),mem.size]
}
function opt(c,d,r){let best=Infinity;for(let mask=0;mask<(1<<c.length);mask++){let C=0,D=0;for(let i=0;i<c.length;i++)if(mask>>i&1){C+=c[i];D+=d[i]}if(D>=r)best=Math.min(best,C)}return best}
let seed=973;const rng=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n};let cases=0,states=0;
for(let t=0;t<800;t++){
 let q=1+rng(4),c=Array.from({length:q},()=>rng(4)),d=Array.from({length:q},()=>1+rng(3));
 if(c.reduce((s,x,i)=>s+x+d[i],0)>14)continue;
 let total=d.reduce((s,x)=>s+x,0),r=1+rng(total),e=rng(Math.min(4,total-r)+1),[v,st]=live(c,d,r,e),f=opt(c,d,r+e);
 if(v!==r+f)throw Error("online");
 let off=0;function rec(a,left){if(a.length===q){if(left===0)off=Math.max(off,opt(c,d.map((x,i)=>x-a[i]),r));return}
  for(let j=0;j<=Math.min(d[a.length],left);j++)rec([...a,j],left-j)
 }rec([],e);
 if(f<off||f>(1+Math.ceil(e/Math.min(...d)))*off)throw Error("ratio");
 cases++;states+=st
}
if(cases!==700||states!==195059)throw Error("census");
```

## Historical routes

- [June S42 k-witness hierarchy](https://github.com/eliottcassidy2000/math/blob/64a7b56e8420186da42ddc754d385e9015e8c640/05-knowledge/hypotheses/HYP-3741-the-witness-hierarchy-k-witness-three-gap-rigidity.md) turns missing residue pairs into a concrete transversal witness. Here one deliberately defeats the current shore union and invokes a surviving offline witness, rather than relying on a cardinality slogan.
- [Legendre/Eisenstein three-set Venn correction](https://github.com/eliottcassidy2000/math/blob/e364336364cfc90a3ab27608d6811bd32dcc4693/07-reflections/the-three-modes-are-parity-stratified-and-lrc14-is-eisenstein-compose-legendre.md) shows why a shared region cannot always be charged independently. The union construction pays each shore fee once even when multiple offline covers overlap.
- [July S330 witness-versus-accounting distinction](https://github.com/eliottcassidy2000/math/blob/7f5f303d17b830a2312d63acf2222a84bc586ef7/07-reflections/scale-extremity-not-witness-vs-accounting.md) records the difference between existence of a certificate and an explicit witness. Here the adaptive adversary is separate from the offline existential cover; the quantitative union conversion closes the sharp possible cost ratio for this Cartesian setting.

This is marked independent-tuple incidence, not a valid-partition, prime-adjacency, or unmarked-tournament theorem.
