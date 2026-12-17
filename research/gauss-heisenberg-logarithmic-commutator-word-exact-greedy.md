# Logarithmically many commutators suffice for exact field-partition recovery

[Weil’s unbased single-count decoder](https://github.com/eliottcassidy2000/math/blob/700b5031487741c497387d0d239eb433cd8d44b7/research/weil-heisenberg-archived-field-partition-one-commutator-count.md) can recover a Heisenberg field partition with k≥ceil(D/2) commutators by unpacking all rank-histogram digits. The same count recovers the partition whenever **p^(2k−1)≥D**, with a greedy rational decoder rather than raw base digits. In particular k can be logarithmic in the total degree D. This is a sufficient bound and does not claim the least possible k. [Hardy’s commuting tuple count](https://github.com/eliottcassidy2000/math/blob/4d12c7f6fa4793694626d88f1853bc4f24d9a28a/research/hardy-heisenberg-field-partition-single-commuting-tuple-count.md) uses a different relation, requiring every pair to commute; the test here constrains only the product of k commutators.

## Positive factor buffer and exact decoder

Let λ=(d_i) have total degree D and let x=p^(−(2k−1)). Weil’s Fourier computation gives the probability π for a product of commutators to be identity. The normalized rational value R=p^D π factors as
```
 R = ∏ f(d_i),    f(a)=1+(1−p^−a)x^a .
```
For any a≥1, from log(1+t)≥t/(1+t) we have, strictly,
```
 log f(a) > [(1−1/p)/(1+1/p)] x^a ≥ x^a/2
```
since p≥3, x≤1/p, and t=(1−p^−a)x^a>0. In contrast a collection of parts all ≥a+1 contains at most D/(a+1) parts, and log f(d)<x^d. Their total logarithm is strictly below (D/(a+1))x^(a+1)≤x^a/2 if Dx≤1. Thus even the entire tail is smaller than one copy of the leading factor. This is stronger than locating the first differing part and gives a decoder.

Walk a=1,…,D in order. While the remaining rational R≥f(a), output a and divide R by f(a). Then continue to a+1. If a copy of f(a) is present, all other factors are at least one and the loop runs. Once all copies are gone, the tail bound forces R<f(a). The proof uses logarithms but the algorithm compares and divides exact rationals by integer cross-products. In particular it does not need arithmetic factorization of the large count. Equivalently one can use the slightly wider sufficient guard Dx≤2(1−1/p)/(1+x), by retaining the two bounds before replacing their constants with 1/2.

This output is the field partition, not named generators and not reconstruction from the exterior homology tower. No count of prime tuples or proof of an arithmetic gluing theorem follows. The [underlying marked permutation-port result](https://github.com/eliottcassidy2000/math/blob/5055512e4dc6c802ff3e3886dc6a00dd026e0800/research/heisenberg-latin-field-partition-first-permutation-gap.md) and [named orbit scale synchronization](https://github.com/eliottcassidy2000/math/blob/c72e4d3132269456742149cbf85b0843a0b98556/research/heisenberg-marked-minimal-orbits-recover-commutator-and-field.md) answer different questions.

Archive side draws: [the superincreasing strong-seam inverse](https://github.com/eliottcassidy2000/math/commit/6585c8bc62d58fa2abb0911fa5bda75615bc888c), [Zeckendorf staircase strips](https://github.com/eliottcassidy2000/math/commit/c81ebafa90713acb2c8c7dca53184c89490f6f94), and [the bounded-factor aliquot replay at 820](https://github.com/eliottcassidy2000/math/commit/174f51a03e143d370bcea446d2380c8fdb6c1aaa). Their operational common point is that a recoverable leading piece can be removed while ensuring the entire unseen remainder cannot fake one more copy. This proof uses only the explicit positive factors above.

## Exact replay
Decode every partition through D=32 for p=3,5,7, 131457 cases in total. The same finite scan finds no collision even at k=1; that observation is not extrapolated.
```js
function* parts(d,lo=1){if(d===0){yield [];return;}for(let t=lo;t<=d;t++)for(const tail of parts(d-t,t))yield [t,...tail];}
function kMin(p,D){let k=1;while(p**(2*k-1)<D)k++;return k;}
function make(p,D,k){
 const b=BigInt(p);const P=Array.from({length:D+1},(_,d)=>b**BigInt(d));
 const M=P.map(q=>q**BigInt(2*k));
 const F=M.map((m,d)=>m+P[d]-1n);
 return [M,F];
}
function decode(N,M,F,D){let den=M[D],out=[];
 for(let a=1;a<=D;a++){while(N*M[a]>=den*F[a]){out.push(a);N*=M[a];den*=F[a];}}
 if(N!==den)throw Error("residual");
 return out.join();
}
function audit(){
 let count=0,one=0;
 for(const p of [3,5,7])for(let D=1;D<=32;D++){const k=kMin(p,D),[M,F]=make(p,D,k),[,L]=make(p,D,1),seen=new Set();
 for(const seq of parts(D)){const N=seq.reduce((q,d)=>q*F[d],1n);
 if(decode(N,M,F,D)!==seq.join())throw Error("decode");
 const single=seq.reduce((q,d)=>q*L[d],1n);
 if(seen.has(single))throw Error("single-count collision");seen.add(single);one++;count++;
 }}
 return {count,one};
}
console.log(audit());
```
