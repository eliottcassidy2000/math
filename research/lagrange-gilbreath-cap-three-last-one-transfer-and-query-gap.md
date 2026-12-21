# Cap-three marked collar: the full transfer is one saturating suffix counter

**PROVED** for an integer word on {1,2}. This extends [Parmenides's marked-boundary compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/ff1c53ea45409c49163e37156e5daeeca5c413c0/abstract-concepts/gilbreath-one-marked-boundary-exact-two-state-driver-compiler.md): therein an integer cone at cap three gives this word exactly, not just its parity. Here we price the full input-output transfer in the sense of the [archived larger-alphabet transfer obstruction](https://github.com/eliottcassidy2000/math/blob/03e5684d45c69867ab28738b3c9d6b5d6ebcbba1/research/gilbreath-wall-full-transfer-coding-threshold-six.md) and separate fixed from adaptive queries. This does not assert the cone shape or a height bound on primes.

Let there be a≥1 ones and b twos; S=a+2b. Let t be the number of twos after the last one. The word acts on x≥0 by successive F_d(x)=|x−d|. Its entire action is
```
x >= S               : x-S
0 <= x < S, S-x odd  : 1
0 <= x < S, S-x=2m   : 2*(min(t,m) mod 2).
```
Any zero drivers can be omitted. If there is no one, the action is simply the b-fold iterate of F_2.

Before reaching height at most 2, every operation subtracts its argument. The completed interval [0,2] is invariant; total subtraction parity remains exact. Consequently x≥S gives literal subtraction, and x<S of opposite parity to S gives output 1. In the even case, at the last one the output is max(0,x−(S−2t)) = 2 max(0,t−m). To justify this exactly: if the formal difference to that point is at least 2 then no reflection can have occurred yet; otherwise the integral difference is ≤0 and the input at that last one is an odd height which has reached 1, hence the output is 0. The remaining t twos subtract two until zero and then toggle 0 and 2, giving the formula.

In particular, the only order information the entire input-output map needs, once the counts are known, is t, not an entire prefix or permutation. For cooling under arbitrary word reorderings, use the formula with any feasible suffix count. More explicitly, if x≤S has the same parity as S, x<S, and b>0, then some words succeed and some fail: choose t=0 and t=1, respectively. At x=S or x=S±1 (when nonnegative) every ordering cools; at x>S+1 no ordering cools.

## Exact query gap with counts known

Assume neither first nor last letter is prescribed, so t=0,...,b are all feasible. A query specifies a hypothetical entering height x and returns its output. It suffices to ask whether it cooled, since every informative query uses x=S−2m and its output is 0 or 2. Thus the first line of the formula gives no more information than an uninformative known constant, and every informative query reads parity of min(t,m).

- **Fixed bank: exactly b queries.** For 1≤m≤b−1, the pair t=m−1 and t=m+1 differs only at query index m. The last neighboring pair b−1,b is identical for every earlier query index and requires one index at least b. Conversely indices 1,...,b suffice: any distinct t<t' differ at index t+1.
- **Adaptive bank: exactly ceil(log2(b+1)) in the worst case.** There are b+1 distinct maps and each informative answer is binary. For b≥1 query index b first to learn parity of t. Thereafter take any query index m of opposite parity: the result differs from the known parity of t exactly when t≥m. These thresholds lie precisely between the remaining same-parity candidates. Balanced binary search takes at most ceil(log2(ceil((b+1)/2))) more queries, so the information lower bound is attained. For b=0 no query is needed.

The diagnostic locations x=S−2m for 1≤m≤b are all legal because S−2b=a. A compiler that fixes the first letter may reduce the feasible t set (the formula itself is unchanged). This is a model of hypothetical controlled test heights, not an assertion that the actual prime collar allows choosing its incoming height. A useful arithmetic direction is to certify the trailing run and the total driver sum on a genuine local cone, then apply the exact map to an independently bounded incoming height.

Direct replay: for all binary words of lengths 1 through 12 with at least one 1, and all heights 0 through twice the word length plus 2, direct folding agrees with the formula (204,606 comparisons):
```js
let n=0;
for(let k=1;k<=12;k++)for(let mask=0;mask<(1<<k);mask++){
 const w=Array.from({length:k},(_,i)=>1+((mask>>i)&1));
 if(!w.includes(1))continue;
 const S=w.reduce((a,b)=>a+b),t=k-1-w.lastIndexOf(1);
 for(let x=0;x<=2*k+2;x++){
  const ref=w.reduce((a,d)=>Math.abs(a-d),x), d=S-x;
  const y=x>=S?x-S:(d&1)?1:2*(Math.min(d>>1,t)&1);
  if(y!==ref)throw Error([w,x,y,ref]);n++;
 }
}
console.log(n);
```
