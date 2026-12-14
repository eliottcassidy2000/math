# The first Hart multiplier in a rational neck

[Weil's density-one X^(1/3) threshold](https://github.com/eliottcassidy2000/math/blob/db66eb5a0709847e6f572ff4285d613f43f9d4d7/research/weil_balanced_semiprime_multiplier_cubic_threshold_20261214.md) leaves short-denominator neighborhoods exceptional. [Lagrange's worst-case result](https://github.com/eliottcassidy2000/math/blob/471b3999f7d9810101824d73602acdef19ab4914/research/gilbreath_balanced_semiprime_worst_case_multiplier_square_root_barrier.md) independently finds exponent one half there. Here is the exact first multiplier and its next asymptotic term inside each fixed rational neck.

Let q<r be odd primes, fix coprime integers A>=B>=1, and put g=Br−Aq. Assume g/sqrt(q) is in a fixed compact interval strictly above sqrt(8A), while q tends to infinity. The test is the standard first center a=ceil(sqrt(kqr)) with the proper gcd check. Define j=2 if A and B are both odd, and j=1 otherwise. Define v_- to be the smaller real root of
`(jq−v g)^2 = 4B[(2Aq+g)v+jq−B].`
Take v to be the smallest integer strictly above v_- such that u=(Av+j)/B is an integer of the same parity as v. Then the **least successful multiplier** is exactly k=uv for all sufficiently large q in this regime. In particular
`k = (A/B) j² q²/g² − [2(A/B)j sqrt(8ABj)] q²/g^(5/2) + O(sqrt(q)).`
For the 1:1 neck this is 4q²/g²−16q²/g^(5/2)+O(sqrt(q)). The term of order q^(3/4) comes from the width of the first-center square strip, not from a different rational approximation.

## Proof

On a proper gcd hit, the factors of kqr are uq and vr in some order, with u,v positive and uv=k, unless k contains either prime and a repeated copy is involved. In fact the same representation still holds when k contains a factor prime, since proper gcd separates q and r across the two factors. Their parity agrees since they are a−b and a+b. The first-center condition is exactly b²<2a−1 for b=|uq−vr|/2 and a=(uq+vr)/2.

For j'=Bu−Av, their difference is (j'q−vg)/B, so the first-center condition is just the strict quadratic inequality above with j' in place of j. The allowed j' are multiples of gcd(B−A,2B), namely j; at j the congruence for v gives an arithmetic progression of period 2B/j. For j'=0 we have (u,v)=(At,Bt). Since g²>(8A+δ)q for a fixed δ>0, t²g²>=4[t(2Aq+g)−1] at all t>=1 for q large, so this rail never passes.

At the positive j, the quadratic passes near v_0=jq/g. Its root window has length comparable to q^(1/4), so there is a member of the fixed parity progression and the resulting k is O(q). For any competitor no bigger, first-center success makes uq and vr comparable: their difference is O(sqrt(a)), and a=O(q^(3/2)). Hence u,v=O(sqrt(q)), and
`j'q−vg=O(q^(3/4)).`
A negative j' is impossible, and a positive one is bounded. For j'>j this forces k=(A/B)(j')²q²/g²+O(q^(3/4)), strictly larger than the j construction by an order-q difference. On the winning j rail uv strictly increases with v, so choose the first progression member in the strip. At v_0 the right side of the quadratic is 8ABj q²/g+O(q). Solving the displaced quadratic gives `v_0−v_- = sqrt(8ABj) q/g^(3/2)+O(1)`; rounding in the fixed progression adds O(1). Expanding uv then gives the stated second term.

The neck really occurs in primes without a gap conjecture. As in the parallel worst-case result, for A=B=1 put primes in [Y,1.1Y] into bins of width M sqrt(Y). Cauchy-Schwarz and the prime number theorem give order at least M Y^(3/2)/log²Y within-bin pairs. By [Montgomery and Vaughan's Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708), the pairs within any fixed A_0 sqrt(Y) of each other number at most a constant times A_0 Y^(3/2)/log²Y. Choose A_0>4 and then M sufficiently larger than A_0. The remaining pairs are in a fixed neck, with products in [Y²,2Y²]. Thus the q-order multiplier on this exceptional family concerns genuine balanced semiprimes. It does not identify the fold-selected set or give a short schedule for finding the multiplier.

## Replay

The replay compares the closed root rule with every literal square-and-gcd probe through its predicted minimum at 384 prime pairs near 1:1, 2:1, 3:2 and 5:3, totaling 632,105 tests.

```js
const mod=(x,m)=>(x%m+m)%m;
const S=new Uint8Array(60001),P=[];
for(let i=2;i<S.length;i++)if(!S[i]){P.push(i);if(i*i<S.length)for(let j=i*i;j<S.length;j+=i)S[j]=1;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const hit=(n,k)=>{const a=Math.ceil(Math.sqrt(k*n)),d=a*a-k*n,t=Math.floor(Math.sqrt(d));if(t*t!==d)return false;return [gcd(n,a-t),gcd(n,a+t)].some(d=>d>1&&d<n);};

function predict(q,r,A,B){
 const g=B*r-A*q, j=((A^B)&1)?1:2;
 const Q=v=>4*B*((2*A*q+g)*v+j*q-B)-(j*q-v*g)**2;
 const same=v=>{const u=(A*v+j)/B;return Number.isInteger(u)&&(u&1)===(v&1);};
 const mid=Math.round(j*q/g);if(Q(mid)<=0)throw Error("center");
 let lo=0,hi=mid;while(lo<hi){let m=(lo+hi)>>1;if(Q(m)>0)hi=m;else lo=m+1;}
 while(!same(lo))lo++;
 if(Q(lo)<=0)throw Error("neck interval");
 return {v:lo,k:lo*((A*lo+j)/B),j};
}
let L=0,rows=[];
for(const[A,B]of [[1,1],[2,1],[3,2],[5,3]]){
 let n=0;for(let i=0;i<P.length&&n<115;i+=19){
  const q=P[i];if(q<10000||q>28000)continue;
  const r=P.find(p=>B*p>A*q+Math.sqrt((8*A+12)*q));
  if(!r||B*r-A*q>12*Math.sqrt(q))continue;
  const z=predict(q,r,A,B),m=q*r;
  for(let k=1;k<=z.k;k++){if(hit(m,k)!==(k===z.k))throw Error(JSON.stringify({A,B,q,r,z,k}));L++;}
  n++;
 }
 rows.push([A,B,n]);
}
console.log({rows,L});
```
