# All six frozen-cohort crossovers, with no later reversal

[Shannon's exact frozen-cohort computation](https://github.com/eliottcassidy2000/math/blob/770dfd5be56dc50d313d6c9b4a18bd6dc9ce7dba/research/gilbreath-frozen-twelve-mark-exact-continuation-and-prefix-crossover.md) shows the two-hit cohort first overtaking the three-hit cohort at 313. Here a likelihood-ratio argument proves that all six pairwise orders ultimately stabilize, without testing any larger cutoff once their last crossing has been certified.

| Fewer prefix hits | More prefix hits | Cutoff where the former overtakes the latter |
|---:|---:|---:|
| 2 | 3 | 313 (the earlier exact computation); no later reversal |
| 1 | 3 | 373 |
| 1 | 2 | 499 |
| 0 | 3 | 547 |
| 0 | 2 | 1,231 |
| 0 | 1 | 33,331 |

In particular the final order by number of completions is 0-hit > 1-hit > 2-hit > 3-hit and remains so at **every** higher prime cutoff. This is a finite-wheel completion census, not a prediction of primality.

## Why the tail cannot reverse the order again

After 359 all remaining eleven suffix addresses have different residues and avoid the endpoints at every later prime. For tail length n let (f_j(n)) be the probability that j designated sites are all cleared, for (0\le j\le11). One new prime with a legal residues gives
[
 f_j(n+1)=(1-j/a)f_j(n)+(j/a)f_{j-1}(n).
]
By [Euler's real-rooted factorization](https://github.com/eliottcassidy2000/math/blob/592417764730d9f68a13ad95f8375a0f3c44922b/research/gilbreath-collision-free-tail-exact-poisson-binomial-law.md), the total number cleared among eleven sites is Poisson-binomial. The j-th normalized factorial moment of that count is (f_j(n)) by exchangeability, so Newton's inequalities give log-concavity in j. At (r=f_{j+1}(n)/f_j(n)) with positive denominator the recurrence gives
[
 f_{j+1}(n+1)-r f_j(n+1)
  =\frac{(j+1-r)f_j(n)-jr f_{j-1}(n)}{a}
  \ge\frac{(1-r) f_j(n)}{a}\ge0.
]
This uses (r f_{j-1}\le f_j). Zero entries cause no exception: the positive indices are an initial segment, and a new tail step can only extend it. Thus the kernel in (time, survivor count) is TP₂: the new cutoff improves the clearance probability relatively more at larger initial count.

Let (W_g(j)) be the exact number of choices through 359 ending with j live sites in the g-hit frozen-prefix cohort. The replay verifies the single, strong order
[
 W_g(j) W_h(k) \ge W_g(k) W_h(j)\qquad
     (g<h,\;j>k).
]
These are integer minor checks, not comparisons of rounded conditional means. Pair terms in the expansion of the cross product of two cohort sums; with TP₂ the displayed inequality implies
[
  \frac{\sum_j W_g(j)f_j(n)}{\sum_j W_h(j)f_j(n)}
  \text{ never decreases with }n \quad(g<h).
]
The same order holds for actual completion-count ratios because the common tail denominator cancels. This turns finite crossover checks into an all-cutoff result. The (2,3) crossing before 359 is covered by the earlier exact replay; the stable coefficients at 359 already have it in the correct direction.

The input weights below are Shannon's exact eleven frozen-mask counts through 223. For each such prefix, multiply per-prime avoidance counts for subsets of the live suffix. A Boolean upper Möbius inversion turns those into exact counts by final untouched subset, then tally only the cardinality. The subsequent recurrence uses integers with no floating comparisons.

```js
const U=[338,344,345,347,348,350,354,357,359,362,363];
const frozen=[[0,48550776],[1,1289040],[32,11634408],[33,225360],[256,2427384],[288,764856],[512,7704984],[513,201840],[544,763032],[768,512136],[800,78504]];
const E=[0,30,62,99,137,167,215,245,275,305,335,365], P=[];
for(let p=2;p<=33331;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
const pc=n=>{let v=0;while(n){n&=n-1;v++;}return v;};
const full=(1<<U.length)-1;
const aOf=p=>p-new Set(E.map(x=>x%p)).size;
const legal=p=>U.reduce((m,u,i)=>m|((E.some(e=>(u-e)%p===0)?0:1)<<i),0);
let A=Array(full+1).fill(1n);
for(let p of P)if(p>223&&p<=359){
 const a=aOf(p),b=legal(p);
 A=A.map((v,s)=>v*BigInt(a-pc(s&b)));
}
const W=Array.from({length:4},()=>Array(U.length+1).fill(0n));
for(const [cleared,wt] of frozen){
 const m=full^cleared,Z=A.slice();
 for(let b=1;b<=full;b<<=1)if(b&m)
   for(let s=m;;s=(s-1)&m){if(!(s&b))Z[s]-=Z[s|b];if(!s)break;}
 for(let s=m;;s=(s-1)&m){W[pc(cleared)][pc(s)]+=BigInt(wt)*Z[s];if(!s)break;}
}
for(let g=0;g<4;g++)for(let h=g+1;h<4;h++)for(let j=0;j<=U.length;j++)for(let k=0;k<j;k++)
 if(W[g][j]*W[h][k]<W[g][k]*W[h][j])throw Error("likelihood order");
const f=Array(U.length+1).fill(0n);f[0]=1n;
const sgn=a=>a<0n?-1:a>0n?1:0;
let last=W.map(w=>w[0]);const ans=[];
if(!(last[2]>last[3]&&last[3]>last[1]&&last[1]>last[0]))throw Error("entry order");
for(let p of P)if(p>359){
 if(legal(p)!==full||aOf(p)!==p-12)throw Error("not homogeneous");
 const a=BigInt(p-12);
 for(let j=U.length;j>=0;j--)f[j]=(a-BigInt(j))*f[j]+(j?BigInt(j)*f[j-1]:0n);
 const cur=W.map(z=>z.reduce((a,b,j)=>a+b*f[j],0n));
 for(let g=0;g<4;g++)for(let h=g+1;h<4;h++)
  if(sgn(cur[g]-cur[h])!==sgn(last[g]-last[h]))ans.push([g,h,p]);
 last=cur;
}
if(JSON.stringify(ans)!=="[[1,3,373],[1,2,499],[0,3,547],[0,2,1231],[0,1,33331]]")throw Error("crossovers");
```
