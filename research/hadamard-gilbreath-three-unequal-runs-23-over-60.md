# Unequal long runs lower the three-short coefficient to 23/60

For dyadic depth t=3M+2 with M even, take three equal short gaps A, one at the first endpoint, and three runs of B of lengths
    n₁=floor(7M/10), n₂=floor(23M/20), n₃=3M−n₁−n₂.
The last endpoint is long. The usual endpoint Pascal check makes the word hot. These unequal runs give
    limsup log B_min/t ≤ 23/60 = 0.38333… 
for this three-short wheel problem. This improves the equal-run [log(3/2) construction](https://github.com/eliottcassidy2000/math/blob/81dc08534a2c9cd6674c37eeaf27894c13b756c1/research/lagrange-gilbreath-three-short-orthogonal-sieve-log-three-halves.md). It is an admissibility result, not a consecutive-prime witness.

Choose any b>23/20 sufficiently close to 23/20, B=P(bM), and α=81/50. For primes dividing B the offsets reduce to 0,A,2A,3A; ensure A≡0 mod 6. For bM<p≤αM impose A/B=−n₂ mod p. With c=A/B, the three arcs start at c,2c+n₁,3c+n₁+n₂. Thus the last two starts coincide, and the first arc starts n₂−n₁ later: it lies inside the common arc of length n₃+1 because n₂≤n₃. Including the separate offset 0 gives at most n₃+2 occupied residues, strictly less than p for large M. The CRT progression inside 0<A<B therefore has exp((2b−α+o(1))M) candidates.

## Certified tail mean below 0.335

Normalize by p on the continuous unit circle. At x=p/M, u=c/p the limiting arcs have left endpoints j u+P[j−1]/(20x) and right endpoints j u+P[j]/(20x), where P=(0,14,37,60). Covering a prime wheel requires covering its grid, including the extra offset zero. If every grid point except possibly zero is in the three arcs, inflating them outward by at most 2/p yields a covering of the continuous circle. Integer rounding of run lengths adds O(1/p) more to this inflation.

The code below divides x into strips of width 1/1000 and u into cells of width 1/3000. In each cell it enlarges each of the three arcs to its interval of possible reach, rounding outward and then adding 3/K on each end, where K=10^8. As M grows that extra margin absorbs the preceding O(1/p) effects uniformly. If the enlarged arcs do not cover, no discrete forbidden phase lies in that cell for sufficiently large M. All arithmetic before divisions uses exact integers below 2^53; endpoints are rounded outward before wrapping. The certificate counts 1,004,367 possibly forbidden cells over the strips and at most 1716 in any strip. Therefore the forbidden probabilities r_p are bounded away from one, and by the prime number theorem applied to each of the finitely many x-strips their sum is at most (0.334789+o(1))M/log M. The extra O(1/p) from sampling discrete residues contributes o(M/log M). Above 3M+4 the number of offsets itself rules out coverage.

Use Lagrange’s orthogonal lower sieve with d=ceil(0.337M/log M). Its degree 2d+1 certificate transfers to the actual progression with rounding error exp((0.674+o(1))M). The admissible main term has exponent 2b−α>0.68. Hence A exists for every sufficiently large dyadic M of this form. Let b decrease to 23/20 and use t/M→3.

```js
const D=1000,U=3000,K=100000000, P=[0,14,37,60];
let cells=0,maximum=0;
for(let i=1620;i<3002;i++){
 let count=0;
 for(let j=0;j<U;j++){
  let arcs=[];
  for(let k=1;k<=3;k++){
   let L=Math.floor(K*k*j/U)+Math.floor(K*P[k-1]*D/(20*(i+1)))-3;
   let R=Math.ceil(K*k*(j+1)/U)+Math.ceil(K*P[k]*D/(20*i))+3;
   if(R-L>=K){arcs.push([0,K]);continue}
   L=((L%K)+K)%K;R=((R%K)+K)%K;
   if(R<L)arcs.push([L,K],[0,R]);else arcs.push([L,R]);
  }
  arcs.sort((a,b)=>a[0]-b[0]);
  let end=0;
  for(const [a,b] of arcs){if(a>end)break;end=Math.max(end,b);}
  if(end===K)count++;
 }
 cells+=count;maximum=Math.max(maximum,count);
}
console.log({cells,maximum,bound:cells/(D*U)});
```
