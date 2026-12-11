# Sharp Heisenberg transfer banks with whole-chart corruption
2026-12-11 · Heraclitus

[Riemann's exact subgroup-chart minima](https://github.com/eliottcassidy2000/math/blob/41636cd6af2c9a68221034813bbd73979f0a8e0c/05-knowledge/results/heisenberg_minimum_marked_charts_20261211.md) count how many charts recover everything the full bank sees with no faults. Using its augmentation-quotient model, plus the [separate mixed-star fault viewpoint](https://github.com/eliottcassidy2000/math/commit/b71b85df), the optimum for whole-chart corruptions can be computed. A chart is a distinct order-p subgroup of UT₃(F_p), p odd, with all its cosets and moments through order r. One bad chart can corrupt any or all of its entries. The aim is recovery modulo the full bank's blind space, not recovery of analytic Kummer realization.

## Why the small generating quotient gives the exact error metric

Let I be the full row space in the group algebra and m its augmentation ideal. Each chart generates a cyclic left ideal, and by Nakayama a survivor set generates I exactly when its origin highest-moment vectors span I/mI. Therefore the minimum distance in **whole-chart blocks** of the full-profile observation is the smallest number of selected vectors on which some nonzero functional on I/mI is nonzero. Indeed a deletion set can hide a nonzero visible profile exactly when the surviving vectors fail to span. This equivalence makes the quotient sufficient for both upper and impossibility bounds in the error problem. Correcting t arbitrary wrong charts requires and suffices that this distance is at least 2t+1.

## Marked orders 1≤r≤p−2

Put k=p−1−r. The quotient reads homogeneous horizontal forms H(a,b) of degree k. A horizontal projective direction has p distinct subgroup charts, parametrized by its normalized central coordinate c, all giving the **same** quotient functional. The pure central chart has zero quotient functional and cannot help.

If m_i charts are taken on the p+1 horizontal directions, a nonzero degree-k form has at most k projective roots and can vanish at any chosen k of them. Hence the distance is exactly the total number of selected charts minus the sum of the k largest m_i. For a fixed budget N≤p(p+1), balanced multiplicities (differing by at most one) minimize that sum, by pairwise transfers. The exact largest distance at cost N is consequently
```
       N − k floor(N/(p+1)) − min(k, N mod (p+1)).
```
In particular the minimum cost for t corruptions is the smallest N making this at least 2t+1, or impossible if the full bank fails the inequality. At r=p−1 any chart individually sees the full profile, including the central chart, so 2t+1 distinct charts are necessary and sufficient when available.

## Unweighted charts: exact budgets for every number of errors

Here the quotient reads H(a,b)+c R(a,b) with deg H=p−1, deg R=p−2. Normalize each horizontal direction once and choose whichever c's are desired, so projective points (a:b:c) form horizontal fibers on rays through (0:0:1). The central chart gives no quotient condition. If R=0, the optimum nonzero H can be supported on any two horizontal directions; multiply linear factors at the other p−1 directions. Thus the sum of the two smallest m_i is always an upper bound for chart distance. If R≠0, it is nonzero on at least three directions, and on each its affine function of c can vanish at at most one selected chart.

It follows that the **exact minimum distinct-chart budgets** for r=0 are
```
    t=0:         2p−1  (Riemann);
    t=1:         2p+2;
    2≤t≤p−1:     (p+1)(t+1)−1;
    t≥p:         impossible.
```
For t≥2, the two-smallest constraint forces total cost at least (p+1)(t+1)−1. Indeed if m₀≤m₁ are the smallest, m₀+m₁≥2t+1; minimizing m₀+p m₁ gives m₀=t,m₁=t+1. Take these multiplicities, with all other directions of multiplicity t+1. The R=0 distance is at least 2t+1, and R≠0 gives at least (t−1)+2t=3t−1≥2t+1. At most p choices of c are needed per direction. The upper bound 2p on the full bank distance follows already from R=0.

For one error the two-smallest bound initially gives only 2p+1, with one direction of multiplicity one and every other direction of multiplicity two. Let Q be the sole chosen point on that first ray. There are p projective lines through Q other than its ray to the center, and the other 2p chosen points lie on those p lines, so some line through Q contains two of them. Those two are on distinct horizontal rays. The line is not through the center and has equation c=L(a,b). Choose R supported on exactly the three horizontal directions just obtained (product of the linear factors at the other p−2), and use H=−LR. Then on each of these three fibers one selected chart vanishes, leaving at most 0+1+1=2 visible charts, a contradiction. Taking two choices for every direction gives distance at least three and attains 2p+2.

In particular ternary unweighted banks require 5, 8, and 11 charts for 0, 1, and 2 bad charts, and cannot correct three. This is a different model from a single mixed scalar at a projective direction.

## Exact ternary replay

Enumerate the 242 nonzero quotient functionals and every subset of the twelve useful subgroup charts. The largest achievable distance by budget 0,…,12 is [0,0,0,0,0,1,2,2,3,3,4,5,6].

```js
const replay=function replay(){
 const p=3,S=[[0,1],[1,0],[1,1],[1,2]],cols=Array.from({length:12},(_,i)=>i);
 const pop=x=>{let s=0;while(x){x&=x-1;s++;}return s;};
 const codes=[];
 for(let z=1;z<3**5;z++){
  let t=z;const c=Array.from({length:5},()=>{let u=t%3;t=(t-u)/3;return u;});
  let mask=0;for(const i of cols){const [a,b]=S[Math.floor(i/3)],v=i%3;
   if((c[0]*a*a+c[1]*a*b+c[2]*b*b+v*(c[3]*a+c[4]*b))%3)mask|=1<<i;
  }
  codes.push(mask);
 }
 let max=Array(13).fill(0),count=Array(13).fill(0);
 for(let M=0;M<1<<12;M++){
  const n=pop(M),d=Math.min(...codes.map(x=>pop(x&M)));
  if(d>max[n]){max[n]=d;count[n]=1;}else if(d===max[n])count[n]++;
 }
 return {max,count};
};
if(String(replay().max)!=="0,0,0,0,0,1,2,2,3,3,4,5,6")throw Error("replay");
```
