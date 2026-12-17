# Two horizontal valuation marks can make rounding losses superadditive

Use the fixed 24-tile primitive frame, 672a−275b=±1, with sides measured in units of 24. Compare all four screens on the **same** base: both odd distinct primes p,q>24 must divide a, then require exact valuation one at neither, either, or both. This common base is essential; comparing the two different single-prime base scales does not isolate the deletion effect.

Let K=pq, D=275, A=672K, L=AD and write a=Kt. Each coarse period t mod D has two marks, at r and D−r, with r=(672K)^(-1) mod D. The shorter side is At−1 on the plus family and At on the minus family. The t-spacings alternate between d=|D−2r| and D−d. Strengthening the p-mark deletes exactly t divisible by p, and similarly for q. A shift by one coarse period changes t by D, invertible modulo both primes. Thus any two prescribed starting congruences from distinct primes can be superimposed by CRT.

## Sharp deletion lengths

Two consecutive marks can always be deleted by assigning a different prime to each. Three can be deleted exactly when at least one prime divides one of the two t-spacings: within three marks two must share a prime, and they cannot be the outer pair at distance D. Conversely assign that prime to the adjacent pair and the other prime to the third. A run of five is impossible: three same-sign marks have pairwise t-distances D or 2D, so no prime can cover a pair, and there are only two primes.

For four consecutive marks with starting spacing e in {d,D−d}, their relative positions are 0,e,D,D+e. Neither prime may cover both same-sign marks. The two possible pairings imply exactly one of the following tests:
- pq divides e;
- one prime divides D−e and the other divides D+e.

Conversely the tests give a CRT assignment. For p,q>24 the first test is impossible because pq>D. The second would have both primes below 550. The finite exact check below excludes every such pair at valuation one in this template. Therefore simultaneous strengthening deletes at most **three consecutive marks**, with the displayed divisibility test separating the sharp two- and three-deletion cases. Example: p=29,q=73 gives r=174, spacing 73, and three deletions.

## A strict superadditivity example

With p=29 and q=37, both single-prime screens delete isolated marks, but their union can remove adjacent marks across either spacing. The unmarked coarse gaps in shorter-side units are 66,337,151 and **131,953,249**, with sum L=198,290,400. Either isolated screen raises the maximum to L, an increase of 66,337,151. Using both raises it to **330,243,649** (=2L minus the smaller coarse gap), an increase of 198,290,400. That exceeds the sum 132,674,302 of the separate increases.

There is a direct witness. The two deleted t-positions 17,279 and 17,371 have residues 229 and 46 mod 275; 17,279=37·467 and 17,371=29·599. The surviving neighboring positions are 17,096 and 17,554. Taking the difference of their shorter sides gives 330,243,649. To convert any displayed loss to physical side units, multiply by 24.

The input is [the single-prime adjacency calculation](https://github.com/eliottcassidy2000/math/blob/a12483d28966664198a1f4176a4769902a94826a/research/ramanujan-mondrian-gap-one-adjacent-prime-deletions.md). The method mirrors the [finite-drift Gilbreath sieve](https://github.com/eliottcassidy2000/math/blob/9878f0ac45f55f514328e21c72c58979c74d96bf/research/littlewood-gilbreath-finite-drift-palette-prime-wall.md): choose a separate local witness for each obstruction, then align the witnesses before comparing widths. Here it is overlap of deletion runs, not a claim about prime-gap behavior.

## Exact replay

```js
const D=275,gcd=(a,b)=>b?gcd(b,a%b):a;
const bad=[];
for(let p=25;p<2*D;p++){
 if(gcd(672*D,p)!==1 || !isPrime(p))continue;
 for(let q=p+1;q<2*D;q++){
  if(gcd(672*D,q)!==1 || !isPrime(q))continue;
  let r=1;while(672*p*q*r%D!==1)r++;
  const d=Math.abs(D-2*r);
  if([d,D-d].some(e=>e%(p*q)===0||
    ((D-e)%p===0&&(D+e)%q===0)||
    ((D-e)%q===0&&(D+e)%p===0)))bad.push([p,q]);
 }
}
if(bad.length)throw Error(JSON.stringify(bad));
function isPrime(n){for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2;}
function maxima(p,q){
 const K=p*q,A=672*K,T=D*K,mark=[];
 let r=1;while(A*r%D!==1)r++;
 for(let t=0;t<T;t++)if(t%D===r||t%D===D-r)
  mark.push([A*t-(t%D===r?1:0),t]);
 return [()=>true,t=>t%p!==0,t=>t%q!==0,t=>t%p!==0&&t%q!==0].map(f=>{
  const a=mark.filter(([,t])=>f(t));
  return Math.max(...a.map(([x],i)=>(a[(i+1)%a.length][0]-x+A*T)%(A*T)));
 });
}
if(JSON.stringify(maxima(29,37))!==JSON.stringify([131953249,198290400,198290400,330243649]))throw Error("rounding");
if(maxima(29,73)[3]!==2*672*275*29*73)throw Error("three deletions");
```
