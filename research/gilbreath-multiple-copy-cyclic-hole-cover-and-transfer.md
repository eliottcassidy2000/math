# Multiple overlap copies: exact cyclic hole cover and local density transfer

This extends [Euler's two-copy local matching rule](https://github.com/eliottcassidy2000/math/blob/b4b30049393d1179961232851dd07b340db2b7ba/research/gilbreath-wheel-hole-path-matching-density-transfer.md). Let H be the missed residues of a fixed core in F_p and suppose one checkpoint x touches q translated copies x,x+E,...,x+(q−1)E. For E=0 its cost is one per remaining hole, as before. Otherwise take 1<=q<=p (larger q is indistinguishable from p) and reorder by the step E; the copies form a circular interval of length q. This is a local extension model, not a new claim of an actual overlap of three prime windows.

## Cover exactly by cutting at a marked hole

Pick any hole h₀. Try the q intervals containing h₀ as first checkpoint. Delete the covered interval from the circle, and greedily cover the leftmost remaining hole with an interval starting there until none remain. The least number among the q trials is optimal. Indeed, for an optimal cover at least one of the tried intervals occurs. Every other interval meets its complement in one linear segment or the empty set: to meet both ends via the deleted interval would require more than q consecutive positions. On the complement, a first hole can be covered by an interval starting there without losing any still-needed points to its left, and this reaches furthest right. Induct. The greedily chosen intervals are genuine circular checkpoints, even if their terminal positions wrap into the first interval. Empty H has cost zero. Runtime O(pq). For q=2 the formula reduces to the sum of ceil(run length/2) since each nontrivial checkpoint stays in one run when it saves a slot. Already at q=3 it cannot be calculated separately by runs; holes {0,2} have cover number 1 in a circle with at least five positions.

## Count every checkpoint tuple with a q-state trace

In cycle order read a bit s_i marking whether the hole i was selected for inclusion–exclusion (only holes have the option 1). The state d=0,...,q−1 is the capped zero-run length immediately before the next bit. On a zero use d→min(d+1,q−1) with weight z if d<q−1 and 1 otherwise. At a hole also allow a one, d→0 with weight −z. Take the trace of the product of the p position matrices. Each cyclic bit word has exactly one consistent state cycle, even the all-zero word, whose state is q−1. The sign is (−1)^{|J|}, and the exponent counts exactly the covered sites of J+[0,q−1]. Reflection gives the same cardinality for J−[0,q−1], which is the checkpoint exclusion set. Thus the trace Q(z) is the full local signed polynomial. The number of ordered k-tuples that leave a hole is p^k−Σ_j [z^j]Q(z)(p−j)^k. For E=0 use (1−z)^|H|. The two-copy run matrices are a special case; the higher-copy trace retains enough state for holes to interact across a short gap.

## The old 23-wheel core with hypothetical extra copies

Using Euler's unchanged core and four checkpoints, the table lists d with costs <=4. A star means cost 3. For the first row all reported costs are 4.

| copies q | A first | B first |
|---:|---|---|
| 2 | 8 | 13,21 |
| 3 | 2,7,8*,12,15,16* | 11,13,15,16,19,21,22 |
| 4 | 0,1,2,5,7,8*,9,10,11,12,13,14,15,16*,17,18,19,20,22 | 0,1,3,5,6,8,9,10,11,12,13*,14,15*,16,19,20,21,22 |

For replay take T,U in both orders from A=(0,1,3,4,6,9,10), B=(0,3,5,6,8,11,12), for d in 0..22. Write E=d+U[6]−T[6] mod 23. The core is T union (d+U) union (d+E+{U[0],U[1]}) mod 23. First-row agreement is a check, not a reclassification. Additionally we compared greedy cover with all possible subsets of checkpoint starts for every proper nonempty H, all q, and p=3,5,7,11: 23,556 cases. The q-state polynomial was compared with literal enumeration of every J subset of H in all 1,050 cases with p=3,5,7. Here is executable replay for these two checks:

```js
for(let p of [3,5,7,11])for(let q=1;q<=p;q++){
 let z=1<<p,I=Array.from({length:p},(_,x)=>Array.from({length:q},(_,j)=>1<<((x+j)%p)).reduce((a,b)=>a|b,0));
 let exact=new Int8Array(z).fill(127),pop=new Int8Array(z);exact[0]=0;
 for(let m=1;m<z;m++)pop[m]=pop[m>>>1]+(m&1);
 for(let m=0;m<z;m++){let c=0;for(let i=0;i<p;i++)if(m&(1<<i))c|=I[i];exact[c]=Math.min(exact[c],pop[m]);}
 for(let m=z-1;m>=0;m--)for(let i=0;i<p;i++)if(!(m&(1<<i)))exact[m]=Math.min(exact[m],exact[m|(1<<i)]);
 for(let h=1;h<z-1;h++){
  let j=31-Math.clz32(h&-h),K=p;
  for(let a=0;a<q;a++){let s=j-a,c=1,end=s+q-1;for(let i=s+q;i<s+p;i++)if(i>end&&(h&(1<<((i+p)%p)))){c++;end=i+q-1}K=Math.min(K,c)}
  if(K!==exact[h])throw Error([p,q,h,K,exact[h]]);
  if(p>7)continue;
  let A=Array(p+1).fill(0),B=Array(p+1).fill(0);
  for(let J=h;;J=(J-1)&h){let c=0;for(let i=0;i<p;i++)if(J&(1<<i))c|=I[i];A[pop[c]]+=(pop[J]%2?-1:1);if(!J)break;}
  for(let v=0;v<q;v++){
   let d=Array.from({length:q},()=>Array(p+1).fill(0));d[v][0]=1;
   for(let i=0;i<p;i++){
    let e=Array.from({length:q},()=>Array(p+1).fill(0));
    for(let u=0;u<q;u++)for(let j=0;j<=i;j++){
     let x=d[u][j];e[Math.min(q-1,u+1)][j+Number(u<q-1)]+=x;if(h&(1<<i))e[0][j+1]-=x;
    }
    d=e;
   }
   B=B.map((b,j)=>b+d[v][j]);
  }
  if(String(A)!==String(B))throw Error([p,q,h,A,B]);
 }
}
```
