# Sharp anchor budgets for mixed slot and switch erasures

A physical-slot erasure deletes **every** report whose stencil touches that site. Allow up to g such erasures and f further individual switch erasures. At integer radix b, require literal gcd equal to (b−1)^k b^h with 0≤h≤H, where the switches preserve moments 0 through k−1 and k≥2. This extends the [individual-erasure occupancy law](https://github.com/eliottcassidy2000/math/blob/e0a6ccfbb3cbeca405b9619865d2f4e04ffb7d51/research/prouhet-anchor-precision-overlap-sharp-tradeoff.md).

Put D=H+1 and K=f+1. If D≤g no bank works. Otherwise, writing m=D−g, the sharp minima achieved simultaneously are:
- maximum site occupancy c=ceil(K/m);
- number of early anchors n=K+gc;
- total co-occupied pairs D·binom(q,2)+rq, where n=qD+r, 0≤r<D.

Inverting the occupancy bound gives **H=g+floor(f/c)**. In particular disjoint supports cost a worst radix exponent f+g, whereas even an arbitrarily high occupancy still costs g. For example f=4,g=1,H=3 requires seven early anchors in groups (1,2,2,2), imposing three shared pairs.

## Necessity and attainment

At every prime dividing b the individual normalized valuation is the first marked exponent times v_p(b). Erasing the g busiest early sites eliminates all anchors in those start bins, so the smallest m bins must together contain at least K anchors. The largest of these m bins must contain at least c, so each of the top g has at least c: this gives both lower bounds. At fixed total, balancing bins minimizes the sum of binomial pair counts; this minimal sum is nondecreasing in the total. Balance n anchors in the D bins: if K is divisible by m all bins have c anchors; otherwise the top g have c and the smallest m sum to K. Thus all lower bounds are attained by the same histogram.

Realize these starts with n large product stencils and one spare sparse stencil, using disjoint step-prime families as in the cited individual-erasure proof. The spare starts above H. In each large support the first step exceeds the largest previous site and H; all later positions of that support are new. Consequently any physical erasure outside the early starts deletes at most one report. After g slot erasures and f individual erasures, there is an early survivor and at least two total survivors: g deletions remove at most the sum of the g largest early bins (those bins all contain at least one). Coprimality of the unshifted divided jumps, and their unit constant terms, gives the claimed exact literal gcd. The same placement gives the corresponding polynomial ideal by [the geometric-sum Bézout identity](https://github.com/eliottcassidy2000/math/blob/591ebeee8c7af331e4737723b0300a436ab4293d/research/prouhet-universal-erasure-bezout-before-radix-specialization.md). The exact minima here concern overlaps and anchor occupancy, not total width or marks.

## Up to t wrong remaining reports

For the [factorization-free valuation order statistic](https://github.com/eliottcassidy2000/math/blob/f4e9ef1f3890bfb38acb2e52f7bd906ff9838e0c/research/prouhet-errors-erasures-factorization-free-robust-gcd.md), the same sharp formulas hold with K=f+2t+1. The guarantee now is an envelope: the output is a multiple of (b−1)^k and divides (b−1)^k b^H; the radix primes need not all share one excess exponent when reports are wrong. At any p|b, at least 2t+1 early reports must remain before the t corruptions, or changing up to t early reports to higher valuations makes the (t+1)st statistic exceed H·v_p(b). Conversely at least that many early reports guarantee at least t+1 counted valuations at or below the cap after errors. At p∤b there is at most one exceptional honest report above target, and at least 2t+2 reports survive erasures (including the allowance supplied by the spare), so the (t+1)st statistic is exact there. At most t reports fall below the target at any prime. Thus the sharp occupancy-cap law for this read becomes **H=g+floor((f+2t)/c)**. This is not a lower bound for a decoder with extra side information.

The distinction matches the [mixed prime-flag census](https://github.com/eliottcassidy2000/math/blob/8f9f57bab54b33970cb6a880b1248ea9fd2a9b03/research/littlewood-gilbreath-cap42-joint-shift-and-prime-faults.md): removing one physical row removes all its reports, which is not the same as removing one report. No prime-weighted estimate follows.

## Replay: 504 exhaustive small occupancy cases

```js
function verify(f,g,t,D){
 const K=f+2*t+1,m=D-g,c=Math.ceil(K/m),n=K+g*c,q=Math.floor(n/D),r=n-q*D;
 const target=D*q*(q-1)/2+r*q;
 let bestN=Infinity,bestC=Infinity,bestPairs=Infinity;
 function go(L,lo){
  if(L.length===D){
   if(L.slice(0,m).reduce((a,b)=>a+b,0)<K)return;
   bestN=Math.min(bestN,L.reduce((a,b)=>a+b,0));
   bestC=Math.min(bestC,L.at(-1));
   bestPairs=Math.min(bestPairs,L.reduce((a,b)=>a+b*(b-1)/2,0));
   return;
  }
  for(let x=lo;x<=c+2;x++)go([...L,x],x);
 }
 go([],0);
 if(bestN!==n||bestC!==c||bestPairs!==target)throw Error([f,g,t,D,n,c,target,bestN,bestC,bestPairs]);
}
for(let D=1;D<=7;D++)for(let g=0;g<D;g++)for(let f=0;f<=5;f++)for(let t=0;t<=2;t++)verify(f,g,t,D);
```
