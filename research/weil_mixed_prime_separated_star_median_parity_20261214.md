# A closed parity-constrained star median when the top three sheets separate

Fix s≥5 distinct prime sheets p₁<⋯<p_s. Work only within the equal-signed singleton-shift family, with one shift of amplitude p_i on each axis and an opposite central cube of positive integer amplitude c. Put k=s−3, A=∑_{i≤k}p_i, h=p_{k+1}, S=∑p_i, D=2^(s−1), and T=∑_{i≤k}2^(i−1)p_i.

**If h>A, the exact cheapest full-denominator star is as follows.**

- If p₁ is odd, every central amplitude A≤c≤h, and only those, is optimal. The normalized cost is **S−A/2+T/D**.
- If p₁=2, the unique optimal central amplitude is **c=A−1**. The normalized cost is **S−A/2+(T+3)/D**.

In particular the smallest eligible central amplitude can be far from optimal. This is an exact family result, not a lower bound for arbitrary trades.

## Proof

For an active subset I of the sheets, put R(I)=∑_{i∈I}p_i−max_{i∈I}p_i, with R(∅)=0. The [weighted-star formula](https://github.com/eliottcassidy2000/math/blob/8f8e56e06c1d64a9df31213b43573a6fcbbd219d/research/mixed_prime_three_cube_optimum_and_four_cube_full_denominator_20261214.md) is C(c)=S+c−L(c)/D, where L(c)=∑_I min(c,R(I)); full denominator is exactly odd L(c). Also C(c+1)−C(c)=1−#{I:R(I)>c}/D.

Split according to the top three sheets. If zero or one of them is active, R≤A. If at least two are active, R≥h. Each side has exactly D subsets, and both boundary values occur. The unconstrained median interval is therefore precisely [A,h]. This is a signed cutoff use of the [whole-span pivot lesson](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md): individual residual locations can collide, but the two full blocks and their exact multiplicities are retained.

Compute the low half together. For each of the three choices of a unique active top sheet, R is the ordinary sum on the lower subset, contributing 2^(k−1)A. With no top sheet, p_i occurs in R exactly when it is active with a larger lower sheet, in 2^(k−1)−2^(i−1) subsets. Thus the low-half sum is 2^(k+1)A−T. On the median plateau L(c)=cD+2^(k+1)A−T and C(c)=S−A/2+T/D. As k≥2, the loss parity is p₁ modulo two. Odd p₁ proves the first case.

For p₁=2 the plateau is excluded. The low endpoint A occurs three times, each from activating all lower sheets and exactly one top sheet. Consequently L(A−1) is odd and the cost there exceeds the plateau by 3/D. On the right endpoint, R=h occurs exactly twice: activate the sheet h, one larger top sheet, and no lower sheet. All other subsets with at least two top sheets have residual >h. Thus L(h+1) is still even, while the cost has increased by 2/D. By convexity each further step costs at least 2/D, so any eligible amplitude on the right pays at least 4/D. To the left the cost is strictly decreasing as c approaches A, proving uniqueness of A−1.

For {2,3,7,11,13}, the median interval is [5,7], the exact optimum is c=4 and costs 34+3/16. For {3,5,11,13,17}, every c in [8,11] attains 45+13/16. No truth of a prime-gap conjecture is used: the condition merely restricts which sheet banks we price. The identity and optimizer were also replayed on 256 separated banks.

```javascript
function check(p) {
 const k=p.length-3, low=p.slice(0,k), A=low.reduce((a,b)=>a+b,0), h=p[k], D=2**(k+2);
 const T=low.reduce((a,b,i)=>a+b*2**i,0), S=p.reduce((a,b)=>a+b,0);
 const R=[];
 for(let m=0;m<2**p.length;m++){
   let sum=0,max=0;
   for(let i=0;i<p.length;i++)if((m>>i)&1){sum+=p[i];max=p[i];}
   R.push(sum-max);
 }
 let best=Infinity, arg=[];
 for(let c=1;c<=Math.max(...R)+1;c++){
   const loss=R.reduce((a,b)=>a+Math.min(c,b),0);
   if(loss%2===0)continue;
   const C=D*(S+c)-loss;
   if(C<best){best=C;arg=[];}
   if(C===best)arg.push(c);
 }
 const expected=p[0]===2?[A-1]:Array.from({length:h-A+1},(_,i)=>A+i);
 if(best!==D*(S-A/2)+T+(p[0]===2?3:0)||String(arg)!==String(expected))throw Error(String(p));
}
const primes=Array.from({length:249},(_,i)=>i+2).filter(p=>{
 for(let d=2;d*d<=p;d++)if(p%d===0)return false;
 return true;
});
for(let j=0;j<256;j++){
 const k=2+j%5, pool=primes.slice(j%2,12), low=[];
 let state=3+j;
 while(low.length<k){state=(state*16807)%2147483647;const p=pool[state%pool.length];if(!low.includes(p))low.push(p);}
 low.sort((a,b)=>a-b);
 const above=primes.filter(p=>p>low.reduce((a,b)=>a+b,0));
 const start=(j*7)%(above.length-2);
 check([...low,...above.slice(start,start+3)]);
}

```
