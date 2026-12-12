# Every Collatz carry appears within a linear-size parity prefix

**Result.** Let L_k be the least length for which the canonical carries of weight-k shortcut-Collatz parity words include **every** unit modulo 3^k. Then L_k/k converges to a constant in [1.641794…,31/13]. In particular, for every k≥1,
    L_k ≤ 2 + 31 floor((k−1)/13) + 4 ((k−1) mod 13).
This is a support statement, not a time-to-equidistribution statement. Independently, Euclid's carry mixing estimate improves by a factor k: for uniform length-L, weight-k words, total variation to uniform on the units is at most k·3^(k−1)/(2L), and the equal-carry collision error is quadratic in the mixing scale.

## Canonical carry and a uniform block compiler

For a length-L word of weight k, take its source residue r∈[0,2^L), and t=T^L(r). At each step i, the running value is at most 3^(number of odds through i)·2^(L−i)−1: if the next parity is even, use the preceding even input below the odd upper bound; if odd, the shortcut maps the upper bound exactly to the new bound. Hence 0≤t<3^k. After the last odd step the carry is a unit modulo 3, and subsequent even divisions preserve this. In particular an integral carry difference divided by 3^k, for equal-weight prefixes, must be zero: finite inverse damage in the [parity-edit comparison](https://github.com/eliottcassidy2000/math/commit/353c1c82a53740866d8ef1531c1dac3566d2f06c) means the binary tails already agree exactly.

Appending a bit sends the carry to
    E_k(t) = [t+(t mod 2)3^k]/2                       (even),
    O_k(t) = [3(t+(1−(t mod 2))3^k)+1]/2              (odd).
This follows by choosing between r and r+2^L to realize the next parity, so the Boolean support recurrence is exact and does not replace the actual word model.

More importantly, E_k tests membership by doubling modulo 3^k. The inverse membership test for O_k at a carry y in [0,3^(k+1)) is
    y≡2 mod 3, and (2y−1)/3 mod 3^k belongs to the prior set.
Indeed its pre-halving odd input is uniquely recovered in [0,2·3^k). Therefore if a set at weight k is a full lift of a subset modulo 3^a, even extension remains a full lift modulo 3^a, and odd extension becomes a full lift modulo 3^(a+1). Unions preserve this description at fixed weight. Starting from all units at *any* weight ≥1 reduces the appended-r-odds covering problem exactly to starting from the two units at weight one.

Let A_r be the minimum appended length for that reduced problem. The reduction implies A_(r+s)≤A_r+A_s and L_(k+r)≤L_k+A_r. Also A_r≤L_(r+1)−1: start with both weight-one carries, delete the prefix through the first odd of each word, then pad at the start of the appended block by even steps, which permute the full starting unit set. Since L_1=2, this proves
    A_r+1 ≤ L_(r+1) ≤ A_r+2.
Thus Fekete's lemma gives the limit, and the binomial budget binom(L_k,k)≥2·3^(k−1) gives the lower bound as the solution of c log c−(c−1)log(c−1)=log 3. The replay calculates A_1=4 and A_13=31 exactly; repeating the thirteen-odd block yields the upper bound. This is a theorem uniform in k, not an empirical linear fit.

## The last-gap improvement to the mixing clock

Write P=2·3^(k−1), the period of 2 modulo 3^k. Conditional on the first k−1 odd positions, the final odd is uniform in a consecutive interval of m possible positions. As in [Euclid's carry clock](https://github.com/eliottcassidy2000/math/commit/4e3ff3b3d42b31de288c0a4db8bf4b979748fe98), its power of 2 cycles once round the unit group every P positions; earlier terms give a fixed translation divisible by three, which permutes the units. If m=aP+b, residue counts are a or a+1, so the conditional TV is b(P−b)/(mP)≤P/(4m) and the pointwise error is at most 1/m.

A uniform k-subset gives the first k−1 positions a weight proportional to m, the number of ways to complete it. Hence
    E(1/m)=binom(L−1,k−1)/binom(L,k)=k/L
(including k=1 with m=L). Averaging proves TV≤Pk/(4L) and pointwise error ≤k/L. If p_t are the actual carry probabilities, the collision probability satisfies
    0 ≤ Σ p_t²−1/P = Σ(p_t−1/P)² ≤ (P/2)(k/L)²,
using the pointwise bound times the L¹ bound. In particular the collision error relative to the uniform prediction is at most (Pk/L)²/2. None of these estimates says a linear-length uniformly sampled word is near uniform in its carry; the linear bound concerns the existence of a word for every carry.

## Replay

The direct first-cover lengths at k=1,…,10 are 2,6,9,11,14,16,18,20,22,25. The appended-block minima for r=1,…,13 are 4,7,10,12,14,17,19,21,23,25,27,29,31. There are 40,498,950 cumulative reached-state checks across the two exact Boolean passes. The underlying encoding is the [Bernstein–Lagarias 2-adic parity map](https://websites.umich.edu/~lagarias/doc/bernstein.pdf); the scope is finite carry reachability, not the convergence of positive integer orbits.

```js
function saturate(K,base,limit){
 let A=Array.from({length:K+1},(_,k)=>new Uint8Array(3**k));
 if(base===0)A[0][0]=1;else A[1][1]=A[1][2]=1;
 const first=[],sizes=A.map(x=>x.length);let checks=0;
 for(let L=1;L<=limit;L++){
  const B=A.map(a=>new Uint8Array(a.length)),C=Array(K+1).fill(0);
  for(let k=base;k<=Math.min(K,base+L-1);k++)for(let t=0;t<A[k].length;t++)if(A[k][t]){
   const n=sizes[k],odd=t&1;let u=(t+odd*n)/2;
   if(!B[k][u]){B[k][u]=1;C[k]++;}
   if(k<K){u=(3*(t+(1-odd)*n)+1)/2;if(!B[k+1][u]){B[k+1][u]=1;C[k+1]++;}}
  }
  A=B;checks+=C.reduce((s,x)=>s+x,0);
  for(let k=Math.max(base+1,1);k<=K;k++)
   if(!first[k]&&C[k]===2*3**(k-1))first[k]=L;
  if(first.filter(Boolean).length===K-base)break;
 }
 return {first:first.filter(Boolean),checks};
}
const x=saturate(10,0,25),y=saturate(14,1,31);
if(String(x.first)!=="2,6,9,11,14,16,18,20,22,25"||
   String(y.first)!=="4,7,10,12,14,17,19,21,23,25,27,29,31")throw Error("saturation");
console.log(x,y);
```
