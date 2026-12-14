# One left gap can trace a full Gray path, at an exact driver budget

The actual-prime delayed carry in [Hadamard's depth-eight overlap](https://github.com/eliottcassidy2000/math/blob/b552aea6d8641caf8553d256a6c16049972267f3/research/gilbreath_actual_prime_overlap_delayed_carry_depth_eight_20261214.md) changes one left seed against a shared right tape. Across all positive integer tapes, that single variable can in fact traverse all 2^r strict left-boundary sign words at depth r while staying in one residue class. The exact minimum cumulative driver budget is
     
    M(2^r−2)+2,   M≥2, when the residue class may be chosen;
    2(2^r−1),    with no residue restriction (M=1).
     
For a *prescribed* class with least positive representative a (1≤a≤M), the exact M≥2 budget is M(2^r−2)+a+1. The chambers are visited in a reflected Gray order. At M=2 every selected apex is actually 1, so even the **integer** apex misses the whole boundary word. This is an integer-tape result, not a claim that the sharp tape is a consecutive-prime window or that a prime wall can realize all those words.

The [staircase address-versus-survival atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) keeps a route distinct from its toll. Here variation of one input walks every address without requiring a multidimensional independent sign cube, much like the [actual fold-fan tournament dictionary](https://github.com/eliottcassidy2000/math/blob/791d1f5142e0fc76858b827b9ea9d9558520609a/research/ramanujan_gilbreath_depth_three_64_chambers_tournament_address_and_linear_defect.md) separates bit labels from the edges actually traveled.

## Lower bounds from strict interval spacing

Fix a right tape of length r, let b_i be its left-hand entry at depth i (0≤i<r), and let B=sum_i b_i. The variable boundary recurrence is F_0(x)=x, F_(i+1)(x)=|F_i(x)−b_i|. For each declared strict sign word the allowed x are one interval, since after fixing signs each step is affine of slope ±1 and each new inequality imposes one half-line. Full realizability requires each driver to be positive. The all-falling word (left above the driver at every step) occurs precisely for x>B, and for all x>B it is the only word.

To visit all 2^r words in a residue class mod M, there must therefore be at least 2^r−1 positive representatives strictly below B. Their least possible values start at a and are spaced at least M, so B≥M(2^r−2)+a+1. With M=1 one still needs an integer breakpoint strictly between any two successive representatives with different strict words: all possible breakpoints are integers because the affine pieces have slope ±1 and integer intercepts. The preterminal representatives are consequently spaced by at least two, giving B≥2(2^r−1).

## Sharp geometric right tape

For M≥2 put
     
    g_j = M(2^(r−1−j)−1)+2,    j=0,…,r−1.
     
This is a positive descending geometric tape with a common shift. Its first difference drops the shift and gives the same dyadic powers on a shorter tape. So b_0=M(2^(r−1)−1)+2, while b_i=M·2^(r−1−i) for 1≤i<r. The sum is the claimed lower bound.

A scaled dyadic driver list M·(2^(k−1),…,1) produces breakpoint positions M,2M,…,(2^k−1)M by induction: the next earliest fold reflects the shorter dyadic list around the new midpoint, and its own crease gives the middle breakpoint. The derivative on each open interval is ±1, and the middle fold is a genuine crease since the downstream map has a nonzero derivative on the right of zero. Applying the same argument with the displaced first driver b_0 above yields exactly
     
    2, 2+M, …, 2+(2^r−2)M.
     
The leftmost crease is in the positive domain. These 2^r−1 genuine creases delimit all 2^r words because no strict word can occupy two intervals. At a crease, a single comparison flips: otherwise the same point would be the image of two shorter dyadic crease levels, whereas the reflected list and the middle crease are disjoint. Equivalently the word list consists of a reversed shorter list followed by its forward copy with the opposite first sign, which is the reflected Gray recursion.

Pick x_j=1+jM, 0≤j<2^r. Each lies strictly in its chamber as M≥2, and the tape has the same full top residues for every x_j. The apex values alternate 1 and M−1: the crease values alternate 0 and M, with the first crease having value zero and the final slope ascending. For M=2 this is identically 1; all modular rows agree as well in characteristic two. For M=1 just use the construction at M=2, with the positive odd samples, which are all in the only residue class and attain its sharper lower bound.

For a prescribed class a instead of 1, add a−1 to every g_j and every x_j. Only b_0 changes, by the same amount; every subsequent boundary height and all signs remain unchanged. This attains the sharper class-specific budget.

### Conditional prime interpretation

For any fixed r and window modulus, multiply the constructed entire family of gaps by a common K divisible by that modulus and by all primes up to twice the number of designated positions. The sign words and their Gray order survive scaling. Each five-or-more-point pattern separately is admissible: its designated offsets agree at primes dividing K and at remaining small primes, and there are too few forms at larger primes. To force consecutiveness use one extra prime larger than the span per unwanted offset, as in the depth-eight proof, and impose the chosen common base residue. Dickson would then realize all packets as consecutive primes, with common exact right tape and matching prime residues. This dilation loses the sharp unscaled budget, and there is no unconditional all-word statement for actual primes.

## Exact replay

```js
for(let r=1;r<=10;r++)for(const M of [2,3,5,12,30]){
 const g=Array.from({length:r},(_,i)=>M*(2**(r-1-i)-1)+2), B=[];
 for(let t=g;t.length;t=t.slice(1).map((x,i)=>Math.abs(x-t[i])))B.push(t[0]);
 if(B.reduce((a,b)=>a+b,0)!==M*(2**r-2)+2)throw Error("budget");
 let old=null;const words=new Set();
 for(let j=0;j<2**r;j++){
  let x=1+j*M,w="";
  for(const b of B){if(x===b)throw Error("tie");w+=x>b?"1":"0";x=Math.abs(x-b);}
  if(x!==((j&1)?M-1:1)||words.has(w)||(old&&Array.from(w).filter((c,i)=>c!==old[i]).length!==1))throw Error([r,M,j,w,x]);
  words.add(w);old=w;
 }
}
```
