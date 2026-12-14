# The positive first gaps flip every dyadic joint-toll minimizer

Let the interior be n=2^k positive multiples of m, k≥1, and assume its divided word has odd total parity. Let S_L,S_R be the *full* sums of the respective left and right boundary values of its absolute-difference triangle, divided by m. These are the costs of staying on the two respective outside ribs; the initial interior endpoints and the shared deepest interior value are included. For positive prices α,β, the exact universal minimum of αS_L+βS_R is
```
α+β + min_{0≤j≤k}(α·2^(k−j)+β·2^j).
```
Every minimizing parity word is **all odd except for one even gap**, at a binary index of weight j minimizing the displayed price. Conversely every such parity position attains the bound on the tape of m's with one 2m. In particular the unweighted charge is 2+2^floor(k/2)+2^ceil(k/2). The number of minimizing parity words in the unweighted case is binom(k,k/2) for k even, and 2 binom(k,floor(k/2)) for k odd.

The complement matters: the minimum for the *raw parity weights* favors a single odd gap, not a single even gap, as in [Euler's dyadic Pascal result](https://github.com/eliottcassidy2000/abstract-structures/blob/052fd2420c4d583b44676e3ed1d8776c976463d5/cards/marked-ray-escape/gilbreath-dyadic-joint-rib-toll.md). The [positive start correction](https://github.com/eliottcassidy2000/math/commit/e29be53b6b40aa4532deb1a61d72e95866e8ddab) changes the optimizer, not merely its reported cost.

## Correct the two initial tolls by one common flip

Let a be the normalized top parity word, b its lower subset transform, and Z the upper subset transform. The two edge words are b,Zb, and b at the full subset is 1. A bit 1 costs at least one in the divided integer triangle, while a bit 0 costs at least zero except at depth zero, where a positive even gap costs at least two. Thus
```
S_L ≥ wt(b)+2(1−b[empty]) = 1+wt(b+e_empty);
S_R ≥ wt(Zb)+2(1−(Zb)[empty]) = 1+wt(Z(b+e_empty)).
```
The same flip does both because Z e_empty=e_empty. It leaves the full-subset bit unchanged as k≥1.

For completeness, equality in Euler's weighted proof forces all raw minimizers to be coordinate faces, not merely that faces attain the bound. Write the raw word as (u,v) in the last bit, with v ending in 1. When u ends in 0, the two smaller anchored words v and u+v provide the averaged lower bound with prices (α,2β). Equality in the left weight comparison forces u=0: wt(v) itself is one of the two compared weights and must reach wt(u)+wt(v). When u ends in 1, compare the two anchored words u,v with prices (2α,β). Equality in the transformed weight comparison forces Z'(u+v)=0 because the weight of Z'v itself must reach wt(Z'(u+v))+wt(Z'v). Thus u=v. Repeat on the remaining bits. The resulting faces have the form [S contains J] and are the lower transforms of singleton top words e_J. This proves the classification at all positive prices, including ties. The inverse lower transform of e_empty is the all-ones top, hence the extremizers for the actual positive toll have the opposite background. On the word of m's with one 2m, all later normalized rows are binary, so there are no hidden charges beyond the bit bounds.

## One additional integer toll on sufficiently long actual prime runs

Let ℓ be the smallest odd prime not dividing m and let all run primes exceed ℓ. If n≥2ℓ−2, the minimum above cannot be attained by the half-gaps of actual consecutive primes. In an equality case the one even index splits the tape into two all-odd end blocks, at least one of length ≥ℓ−1. From the longer end, all first ℓ−1 top values have parity 1. Its zero-depth toll must therefore be exactly m and its next ℓ−2 parity readings are zero: after the first XOR row a constant prefix vanishes. Equality in the toll forces those entries to vanish as integers. Inductively the first ℓ−1 half-gaps are exactly m. Indeed if the first j are m, the depth-j edge on the next gap g is |g−m|, since the first difference has only a possible last-site defect. The resulting ℓ consecutive primes form an arithmetic progression of step 2m, impossible modulo ℓ. Reversal gives the same argument on the other end.

Thus in the unweighted case the actual paired charge is at least 3+2^floor(k/2)+2^ceil(k/2) in divided units for these lengths and this parity. This does not bound the cheaper rib by half the paired charge, nor establish that the prime-3 wall visits either. Compare the earlier [missing-prime test at small totals](https://github.com/eliottcassidy2000/math/blob/aecfb2835a7f7774a010171f5942eafa83b36af6/research/gilbreath_hot_rib_two_toll_prime_bound_20261214.md) and the [signed total-toll seam range](https://github.com/eliottcassidy2000/math/blob/e27b6af85f5d327c4381fda1c863684d0ac752cb/research/gilbreath_total_toll_exact_signed_interval_20261214.md).

## Replay

Enumerate all odd top words at n=2,4,8,16. Compute the integer triangle on the corresponding least positive representatives (1 for odd, 2 for even), not just its parity. Check the minima and the entire minimizing sets at five different price pairs.

```js
function edges(s){
 let a=s.slice(),L=0,R=0;
 while(a.length){L+=a[0];R+=a.at(-1);a=a.slice(1).map((v,j)=>Math.abs(v-a[j]));}
 return [L,R];
}
function pop(x){let n=0;for(;x;x&=x-1)n++;return n;}
for(let k=1;k<=4;k++){
 const n=1<<k,pairs=[[1,1],[1,2],[2,1],[1,15],[7,3]];
 const M=pairs.map(([a,b])=>a+b+Math.min(...Array.from({length:k+1},(_,j)=>a*2**(k-j)+b*2**j)));
 const count=pairs.map(()=>0);
 for(let w=0;w<1<<n;w++)if(pop(w)%2){
  const v=Array.from({length:n},(_,i)=>(w>>i&1)?1:2),[L,R]=edges(v),j=v.indexOf(2);
  pairs.forEach(([a,b],i)=>{
   const right=pop(w)===n-1 && a+b+a*2**(k-pop(j))+b*2**pop(j)===M[i];
   if(a*L+b*R<M[i] || (a*L+b*R===M[i])!==right)throw Error([k,w,a,b,L,R]);
   if(right)count[i]++;
  });
 }
 if(count.some(n=>n===0))throw Error("missing minimizer");
 console.log(k,M,count);
}
```

## Even nondyadic lengths and the odd case

The common toggle does not depend on dyadic indexing: complementing the whole top toggles just the depth-zero bit on each edge, since the higher differences of the all-ones parity tape vanish. At even length it preserves odd total parity. Therefore the positive-toll minimum at length n=2^k d, d odd and k≥1, is still the formula above, by [Euler's all-length raw result](https://github.com/eliottcassidy2000/abstract-structures/blob/df386f0f79e8fe66772dfd8ebfd693801119cbe5/cards/marked-ray-escape/gilbreath-joint-rib-toll-all-lengths.md). A sharp positive witness repeats the complementary dyadic block d times, taking m for odd entries and 2m for even entries. We classify all extremizers and exclude prime equality only at the dyadic lengths as stated earlier. When n is odd, the positive minimum under odd total parity is α+β, attained by the constant tape of m's; the toggle switches parity instead of preserving it.
