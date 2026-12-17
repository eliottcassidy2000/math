# Primitive Mondrian shape delays are finite; the coprimality delay is not

This answers the [inverse-frontier question](https://app.slack.com/archives/C0CR5PHT4LR/p1797475631157399) for the 24-piece pattern. Here a *shape delay* counts rejected candidates **among already primitive arithmetic solutions**, while the coprimality delay counts raw Bézout parameters lost before any primitive pair. These are different quantities.

A forbidden rational ratio r=s/t in lowest terms has only one primitive positive representative: (a,b)=(s,t). Therefore each shape wall costs at most one primitive candidate and it can do so only at the one signed normalized gap d=Ps−Qt. This holds for any strict equal-area layout with distinct widths and any further valuation restrictions. Write J(d) for the longest run of integers containing no unit modulo rad(|d|), plus one. With only the coprimality constraint, after translating the Bézout parameter by CRT its allowed set is exactly the units modulo rad(|d|), since each prime of d excludes one parameter class. So h directed shape rejections cause a raw delay bounded by (h+1)J(d)−1 from the first raw candidate. Inside a valuation progression whose period is divisible only by marked primes, apply the same argument to unmarked primes; marked ones are either forced harmless or make primitiveness impossible.

For the [24-piece wall list](https://github.com/eliottcassidy2000/math/blob/a76ace31fac7516aa302658e1b14dc1137dd1612/research/mondrian-24-affine-shape-walls-signed-permutation.md), 262 walls land on 261 signed gaps (136 positive and 125 negative). Exactly 258 signed gaps delay the least-area primitive solution: 257 lose one primitive candidate, one loses two. The unique double delay is **d=61,600**, where the candidate parameters 0 and 2 give (275,448) and (825,1792), both defective. Parameters 1 and 3 fail coprimality. The first strict primitive solution is (1375,3136), at step 4. Thus the previously found four-step raw interruption uses two different mechanisms, not four primitive shape defects.

There is **no uniform raw coprimality-delay bound**, even on this fixed pattern. Choose 1<b₀≤P coprime to P (b₀=5 works for P=672). For any H and each i from 0 through H−1, select one prime rᵢ dividing b₀+Pi and impose a₀≡−Qi mod rᵢ. If a prime is selected twice, it is coprime to P, so the two indices coincide modulo it and the prescriptions agree. CRT gives arbitrarily large positive a₀. At d=Pa₀−Qb₀ the first H Bézout candidates (a₀+Qi,b₀+Pi) are all nonprimitive. The next primitive candidate exists by the [primitive sieve](https://github.com/eliottcassidy2000/math/blob/dc8540db87819c8e773a02b5240da34a1d66fbd5/research/mondrian-24-primitive-scale-gap-density.md). Taking a₀ sufficiently large also avoids all 261 signed gaps with a primitive geometric wall, so this unbounded delay is purely arithmetic.

Archive draws: [Jacobsthal-interleaved Collatz trunk](https://github.com/eliottcassidy2000/math/commit/c6b38b11261ad186080cc1a23f6ff8f9fb8ed37d), [coprime interval semigroups](https://github.com/eliottcassidy2000/math/commit/83db1bdac3f414d5e2ee2f1ddacc7ed523438c11), and [golden Smith norm gluing](https://github.com/eliottcassidy2000/math/commit/8a49ddbaa99d77de580a327fa0d07b1dc23fe9b7). The unbounded example uses compatibility of repeated residue prescriptions, not a density estimate.

```js
const W=[768,1280,14080,1408,12672,1584,11088,1848,7700,1540,5775,1925,4200,1575,1920,6720,1680,3465,2688,1792,2240,5040,5376,8960],P=672,Q=275,A=4435200, M=new Map();
function g(a,b){return b?g(b,a%b):a;}
for(let i=0;i<W.length;i++)for(let j=i;j<W.length;j++){
 let z=W[i]*W[j],h=g(A,z),a=A/h,b=z/h,d=P*a-Q*b;
 if(!M.has(d))M.set(d,new Set());M.get(d).add(a+"/"+b);
}
const H={},seen=[];
for(const [d,S] of M){
 let a0=1;while((P*a0-d)%Q)a0++;
 let b0=(P*a0-d)/Q,t0=Math.max(0,Math.ceil((1-b0)/P)),hits=[];
 for(let t=t0;;t++){let a=a0+Q*t,b=b0+P*t;
  if(g(a,b)!==1)continue;
  if(S.has(a+"/"+b)){hits.push([a,b,t-t0]);continue;}
  H[hits.length]=(H[hits.length]||0)+1;if(hits.length>1)seen.push({d,hits,a,b,t:t-t0});break;
 }
}
console.log(M.size,H,seen);
```
