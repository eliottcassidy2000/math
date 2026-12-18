# Growing-window repair: exact density dual and a causal envelope

[Euler's variable-fault construction](https://github.com/eliottcassidy2000/math/blob/826e0e873e5c155d156ddc3c409b7a27ecb0527b/research/gilbreath-universal-repair-variable-fault-envelope.md) assumes d_N/k_N→0. Here is a necessary-and-sufficient zero-density test without that assumption, plus a genuinely causal scheduler when a loss envelope is supplied. The whole discussion is in the [exact cap-three interval model](https://github.com/eliottcassidy2000/math/blob/1edf2eda1e8947a9145d1996a75b63de32395f19/research/gilbreath-cap-three-full-wall-minimum-parity-preserving-edits.md), after any forced initial sites are handled. No assertion about the actual prime heights follows.

## Exact finite dual, and its infinite meaning

Use one-based indexing. Let I_j=[j-k_j+1,j] demand d_j marks, with 0≤d_j≤k_j. Let m(N) be the minimum number of a set that meets all demands with endpoints ≤N, even when k_j and d_j fluctuate. Then
```
m(N) = max over subfamilies F of {I_j : j≤N} of
       |union F| − sum_{I_j in F}(k_j−d_j).
```
With a protected or already marked site set, first subtract its contribution to each demand and restrict the ground order to the free sites; intervals remain intervals in that order.

For the proof, write the primal LP as minimize sum x_i with interval sums at least d_j and 0≤x_i≤1. The interval matrix with the bound rows is totally unimodular: on a transposed interval submatrix, successive row differences turn consecutive-one columns into signed arc columns, with determinants 0 or ±1. The dual has nonnegative integers y_j and z_i, with sum_{j:i in I_j} y_j−z_i≤1 and objective sum d_j y_j−sum z_i. For fixed y take z_i=max(0,sum y_j−1). If a y_j exceeds 1, dropping a copy lowers payment by d_j but saves k_j in penalties, since every site in that interval still has at least one copy. Thus choose y_j in {0,1}; the displayed expression follows. This prices **overlap and the available physical sites** rather than counting demands as independent.

**There exists a universal repair set of natural density zero iff m(N)=o(N).** Necessity is immediate from restriction to a prefix. For sufficiency use the rightmost-fill greedy algorithm, which attains m(N) for each prefix by the interval exchange argument. The union of its choices may backfill past sites; prefix optimality alone does not yet prove density zero for that union. Fix a large position x. If no later step adds a mark at i≤x, the prefix x has at most m(x) marks. Otherwise let N>x be the last step adding any such mark. At that step the entire suffix (x,N] is marked: it belongs to that interval, and a rightmost choice at i≤x cannot skip a larger available site. Consequently N−x≤m(N)=o(N), so N=x+o(x). The final count through x is at most m(N)=o(x). Thus the union has density zero.

The simple conditions from the earlier note really differ. For a counterexample to sufficiency of d_N=o(N), choose a Pascal tape whose 1s occur at positions K_s=2^(3^s), with k_N=K_s on K_s≤N<K_s^3. Demand all k_N sites for every N in [K_s²,K_s³), and demand zero otherwise. Then d_N/N→0 but the demand fills a proportion tending to one by the ends of those plateaus. Conversely, demand all k_N sites only at the single endpoint N=K_s². The disjoint windows then have a union of density zero, even though d_N/k_N=1 infinitely often. Early sites do not affect either example.

## An irreversible online scheduler with a known envelope

Suppose the Pascal k_N are nondecreasing and tend to infinity. If a known nonincreasing function g(k) in [0,1] tends to zero and bounds d_N/k_N, set p_i=g(k_i), and mark i exactly when floor(sum_{j≤i} p_j) increases. This requires only k_i and running mass at the moment of deciding site i: it never returns to a past site. For every i in I_N, k_i≤k_N, so p_i≥d_N/k_N. Hence the window's mass is at least the integer d_N; telescoping floors then gives at least d_N marks, with no factor of two and no padding required. Use p_i=1 for the finite forced prefix as needed. Cesàro averaging gives density zero. An announced sublinear upper demand curve D(k) supplies g(k)=sup_{v≥k} min(1,D(v)/v).

Without a promised envelope, no causal algorithm can guarantee even eventual success on *all* sequences with d_N=o(k_N) while retaining density zero. Already take k_N=N. If a purported algorithm works on the zero-demand continuation of every finite history, its prefix marks on that continuation are ≤N/s² at some arbitrarily late N, before deciding site N. At the s-th such time demand floor(N/s)+2 (take s≥2 and N large); at least one required mark is missing even after the day's new decision. Put zero demands between these times and let s grow. The resulting demands are o(N), but infinitely many fail. This distinguishes the extra input needed before treating a feasible retrospective cover as a live impairment certificate.

## Finite replay

```js
let seed=9741;const rnd=n=>(seed=(1664525*seed+1013904223)>>>0)%n;
const pc=x=>{let n=0;while(x){n++;x&=x-1}return n};
for(let t=0;t<10000;t++){
 const N=1+rnd(7),m=1+rnd(8),I=[];
 for(let j=0;j<m;j++){let l=rnd(N),r=l+rnd(N-l),len=r-l+1;I.push([((1<<len)-1)<<l,rnd(len+1),len,r]);}
 let g=0;for(const [mask,d,,r] of [...I].sort((a,b)=>a[3]-b[3]))for(let j=r;pc(g&mask)<d;j--)if((mask>>j&1)&&!(g>>j&1))g|=1<<j;
 let a=N+1;for(let z=0;z<1<<N;z++)if(I.every(([x,d])=>pc(x&z)>=d))a=Math.min(a,pc(z));
 let b=0;for(let s=0;s<1<<m;s++){
  let union=0,cost=0;I.forEach(([x,d,len],j)=>{if(s>>j&1){union|=x;cost+=len-d;}});
  b=Math.max(b,pc(union)-cost);
 }
 if(pc(g)!==a||a!==b)throw Error(JSON.stringify(I));
}
```
