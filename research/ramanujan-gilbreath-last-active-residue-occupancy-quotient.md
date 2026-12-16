# The last active prime needs an occupancy histogram, not a residue vector

This strengthens the [suffix-multiplicity proposal](https://github.com/eliottcassidy2000/math/blob/689ad9418c0895dc45389413b6c16811f6d75d6e/research/gilbreath-shift-thirty-cap83-marked-clearance-223.md) at the final active step of the [leading cap-83 row](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md). Neither the count alone nor an independent approximation suffices at this step.

Fix a surviving subset S of the original live sites before the last active prime p. Let j=|S| and H_d count legal residue buckets containing exactly d elements of S, for d≥1. For a legal-class count a, the next count is j−d with probability H_d/a, and j with the remaining probability. So (j,H_1,H_2,…) is the **coarsest refinement of j that determines the one-step count law**, since one can recover each H_d from that probability. In particular, protected sites contribute to j only, and residue identity is lost even if two occupied buckets are distinct. The quotient is valid over arbitrary subsets, not just subsets reachable with a specific earlier wheel.

For the published 39 sites, 293 has precisely one coincident legal pair, {15,308}, and no protected sites. Keep only the count and the bit specifying whether both pair members are live. The bit can vary at exactly j=2,…,38. Hence there are **77** histogram states over all subsets, versus 114 states if one keeps the pair's multiplicity separately. If the bit is off the step is clean; if on, the single-deletion probability is (j−2)/a and the double-deletion probability is 1/a. Enumerating all 29 active primes, the minimum is 77, attained at 191, 199, 239, 283 and 293. At 97 the count-plus-histogram bound is 855 nominal states instead of 31,590 raw suffix-multiplicity states. These figures are sizes of state spaces, not the number of reachable CRT classes. At the actual next cutoff [the clearance certificate at 223](https://github.com/eliottcassidy2000/math/blob/af0f7788220a3efc0ae00a9a93974681c7684eae/research/littlewood-gilbreath-cap83-first-clearance-matching.md) uses the more detailed marked data, as does the [reserve ladder](https://github.com/eliottcassidy2000/math/blob/caf049637bceda8dd6e68a89c87968a99e813d8f/research/gilbreath-shift-thirty-cap83-lead-row-colored-pair-reserve.md).

With several active primes, separate histograms generally fail. On six sites take p with legal pair {1,2}, and q with two legal pairs {1,3}, {4,5}. All other sites are distinct legal singletons at each prime. Compare S'={1,2,3,6} and T={1,2,4,5}. Each starts with four sites, one double bucket and two singleton buckets at each prime. A two-step full clear requires a double hit at both primes. At S' their pairs overlap, so clearance is impossible; at T they are disjoint and clearance has probability 1/(a_p a_q). Such partitions can be realized by CRT with arbitrary large distinct p,q. The missing invariant is the incidence *between* the partitions, not another marginal histogram.

### Replay of the nominal census

```js
const E=[0,30,62,99,137,167,215,245,275,305,335];
const R=[2,15,20,48,50,63,68,69,102,104,105,117,119,120,123,132,140,147,159,170,183,189,194,198,204,207,209,218,222,224,228,237,257,258,288,294,300,303,308];
const s=69797929287393764063439298823113n;
const primes=[];
for(let p=3;p<=335;p+=2)if(primes.every(q=>p%q))primes.push(p);
const replay=[];
for(let x=1;x<335;x++)if(!E.includes(x)&&primes.filter(p=>p<=83)
   .every(p=>(s+2n*BigInt(x))%BigInt(p)!==0n))replay.push(x);
if(String(replay)!==String(R))throw Error("row");
const out=[];
for(const p of primes.filter(p=>p>83)){
 const e=new Set(E.map(x=>x%p));const c=new Map;let blocked=0;
 for(const x of R){const r=x%p;if(e.has(r))blocked++;else c.set(r,(c.get(r)??0)+1);}
 const n=[...c.values()].filter(x=>x===1).length;
 const b=[...c.values()].filter(x=>x>1);
 if(!blocked&&!b.length)continue;
 const H=Array(4).fill(0), Q=new Set;
 function loop(i,j){
   if(i===b.length){
      for(let u=0;u<=n;u++)for(let v=0;v<=blocked;v++)
        Q.add([j+u+v,H[1]+u,H[2],H[3]].join(","));
      return;
   }
   for(let k=0;k<=b[i];k++){H[k]++;loop(i+1,j+k);H[k]--;}
 }
 loop(0,0);
 out.push([p,Q.size,(n+1)*(blocked+1)*b.reduce((t,x)=>t*(x+1),1)]);
}
console.log(out.length,out.filter(([,size])=>size<=77),out.find(([p])=>p===97));
```

This is a finite CRT quotient, not a primality model. For the clean-only terminal bank, [equal-mean log balancing gives sharp relaxed extremizers](https://github.com/eliottcassidy2000/math/blob/a389c6a8c7b052f1ae60b3caa1522741198021bc/research/ramanujan-gilbreath-clean-tail-mean-preserving-hazard-majorization.md); it applies separately after conditioning on the remaining histogram state.
