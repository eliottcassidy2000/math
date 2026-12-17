# Long two-band Gilbreath hot runs force a full dyadic period

[Littlewood's isolated-gap cap](https://github.com/eliottcassidy2000/math/blob/a94474c84204e807a0088d885ecd8cb0cccab72e/research/littlewood-gilbreath-isolated-gap-pascal-run-cap.md) uses the odd Pascal stencil when tall gaps act singly. Drop isolation, keep a *common* separation H between the two bands, and long uninterrupted hot runs instead force the entire binary input word to repeat. This gives a sharp marking density with arbitrary stencil overlap and a prime-run wheel bound when the bands have zero width.

## From absolute differences to a periodic binary word

Write the input half-gaps as `g_i=B+H b_i+η_i`, with b_i∈{0,1}, 0≤η_i≤U, d≥1, and H>2E where E=2^(d−1)U. After the first absolute difference the base B cancels, and on the noiseless tape absolute differencing agrees exactly with XOR on {0,H}. The sup deviation at the first step is ≤U, and each further step at most doubles it. Hence `D^d(g)_i>E` iff `(1+T)^d b_i=1` in F₂, where T shifts one position. No separation of marks is needed.

Let L consecutive outputs be hot and write P for the smallest power of 2 strictly exceeding d. The supporting input has L+d positions. Applying (1+T)^(P−d) to the all-ones interval gives zero wherever its window fits. In characteristic 2, (1+T)^P=1+T^P, so **b_(i+P)=b_i holds for every pair inside the supporting word**. If L≥P, the input is a truncation of a circular P-word giving all ones at depth d: one full output period was already observed. Conversely every such circular word and arbitrary allowed noise give an indefinitely hot synthetic tape. If P/2 < d+1, this is a period bound; its minimality follows because any divisor P/2 or smaller would be killed by (1+T)^d, since d≥P/2. A circular period P has no possible smaller nondivisor as its true minimal period either, by the division algorithm for periods of a bi-infinite word.

## Exactly how many marks must a period carry?

Use A(z)=sum b_i z^i over one period. The depth condition is
```
(1+z)^d A(z) = 1+z+...+z^(P−1) = (1+z)^(P−1) mod (1+z)^P.
```
The forward rather than backward shift introduces only a z^d factor on the right, which fixes the circular all-ones vector. Thus A has *exactly* multiplicity s=P−1−d at z=1, and there are 2^d allowable P-words. Their minimum Hamming weight is **2^popcount(s)**, or equivalently the density is at least **2^(−popcount(d))**.

For the minimum, split A=B₀+z^(P/2) C₀=(B₀+C₀)+(1+z)^(P/2) C₀. When s≥P/2 we have B₀=C₀, so the weight doubles the minimum for s−P/2 in half the period. When s<P/2, the sum B₀+C₀ has multiplicity s and weight at most that of A; this yields the half-period lower bound without a factor of two. The induction is attained by A=(1+z)^s, whose support consists of submasks of s. At equality every output is hit by exactly one marked odd-stencil entry: the total number of hits is P and every output must have odd multiplicity. This is a tiling of the circular output by odd supports, **not isolation of the original marked gaps**. At d=2, P=4, the circular word 1100 works with adjacent marks; at d=4, P=8, the word 11110000 works with a block of four adjacent marks. At equal allowed bandwidth any full input period attains the lower density or exceeds it.

## Exact two-valued consecutive prime gaps: a logarithmic run bound

Take U=0 and let the L+d half-gaps be from actual consecutive odd primes. If L≥P, gaps themselves repeat with period P. With r marks per period, the displacement of each phase is the common integer A=2(P B+H r). From the start take m=floor((L+d)/P) complete periods. The m+1 phase-boundary primes form an arithmetic progression. Every prime ℓ≤m+1 that is smaller than the first boundary prime must divide A, since the progression otherwise hits zero mod ℓ. This constrains the whole overlap regime, not merely one isolated equally spaced mark.

For starts in [X,2X] and all boundaries in that interval, if X is large then m+1<X (in fact there are fewer than X primes in the interval, including by parity). Thus the primorial through m+1 divides A. By the prime number theorem in its Chebyshev-function form, m≤(1+o(1)) log A as A grows. For fixed d the maximum-gap estimate used in the cited source gives A=O_d(X^.525) unconditionally, so L≤(.525+o(1)) P log X. A Cramér-scale bound would sharpen that to L≤(2+o(1)) P log log X. For U>0 the *mark* repeats but the physical period sum can drift, so this arithmetic-progression argument is not licensed. No bound for arbitrary gap alphabets or an unconditioned logarithmic bound for Gilbreath follows.

## Replay

The exact check scans 984,884 circular trial words for powers of two through 16 and all 1≤d<P, confirms 2^d allowed words and the minimum Hamming weight in every case:

```js
const pop=x=>x?1+pop(x&(x-1)):0;
let tested=0;
for(let P=2;P<=16;P*=2)for(let d=1;d<P;d++){
 let ct=0,best=P+1;const taps=[];
 for(let j=0;j<=d;j++)if((j&d)===j)taps.push(j);
 for(let a=0;a<2**P;a++){
   let good=true;
   for(let i=0;i<P;i++){
     let b=0;for(const j of taps)b^=(a>>((i+j)%P))&1;
     if(b!==1){good=false;break;}
   }
   if(good){ct++;best=Math.min(best,pop(a));}
   tested++;
 }
 if(ct!==2**d || best!==2**pop(P-1-d))throw Error([P,d,ct,best]);
}
console.log(tested);
```
