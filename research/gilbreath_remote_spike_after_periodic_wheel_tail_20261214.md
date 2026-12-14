# A remote spike defeats every fixed wheel plus a prime-gap growth bound

**Scope.** This is a barrier to a proposed proof strategy, not a counterexample for primes. For any finite initial list of actual consecutive primes starting at 2, any fixed wheel W, and any target depth, there is an increasing sequence extending that prime list with a bad Gilbreath entry beyond the target depth. After its initial prime prefix it passes the W-coprimality screen; it can also be continued so that its gaps are asymptotic to log n (hence its entries are asymptotic to n log n) and eventually avoid every fixed prime divisor. The finite implant can use a tail with no repeated adjacent gaps. The point is that the height of the implanted bad gap is bounded independently of its distance from the initial prime prefix.

This addresses the use of prime-like size and residue information, not the actual consecutive-prime hypotheses. The [Chase–Hunter–Tao work](https://arxiv.org/html/2607.08712v1) obtains almost-sure results in independent models and a deterministic inverse criterion that retains long shallow patterns. Our artificial tails have those patterns; the result does not contradict or replace that approach.

## The exact terminal driver

Work with the original gaps, including first gap 1. Let g have a fixed prefix of m gaps and a bounded dyadic-periodic tail. Append a variable gap x at position N, using indices 0,…,N. In the difference triangle the path that carries the dependence on x meets, in order, the numbers
```
c_s = (D^s g)[N−1−s],   s=0,…,N−1,
```
where D takes absolute differences and the read only involves positions ≤N−1. At depth N on the gap row the answer is the composed fold x↦|x−c₀|↦||x−c₀|−c₁|↦… . In particular if x>S_N=Σc_s, its apex is exactly x−S_N. This is the literal one-sided currying of the [carry atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/figurate-four-zero-grid-curried-gilbreath-carry.md); it is not a sum over unmarked triangle cells.

Let B bound the prefix and the periodic tail, and let U be any uniform extinction time for that cyclic tail (the [dyadic clock bound](https://github.com/eliottcassidy2000/abstract-structures/blob/70418a6c2dc3bb1b2c51b076cc66374f7058e6e5/abstract-concepts/gilbreath-cap-halving-closed-clock-budget.md) supplies one). If s≥U and N−1−s≥m, the corresponding driver is zero, since its entire stencil lives inside the unmodified periodic tail. All drivers are at most B, so
```
S_N ≤ (U+m)B
```
at every N sufficiently large, independently of N. Every fixed prefix column is eventually periodic *in time*, with period a power of two: from time U the rightmost prefix column sees the constant zero driver, and moving left once makes the passage over one driver-period a nonexpansive map of an integer interval. Its attractor is fixed or reflected, so it at most doubles the period. This is the [permanent-interval argument](https://github.com/eliottcassidy2000/math/blob/03a1583fd7e1fbb725931935be88aa556585fd13/research/gilbreath_periodic_shared_fold_permanent_interval_20261214.md) applied successively to physical columns. Thus S_N itself is eventually dyadic-periodic: the first U readings have the periodic tail's spatial phase, and the other possible terms are the m fixed prefix-column time readings. The orbit period here is not the spatial period of a clean rail.

## Passing a finite wheel, and extending at prime-like size

Enlarge the requested wheel to an even multiple W>0, and extend the genuine prefix until the last prime exceeds every prime divisor of W. Use gaps W,2W,W,2W,… beyond it. The tail vanishes at depth U=2, and every new entry stays in the last prime's residue class mod W. At any desired sufficiently remote position N, replace one tail gap by a fixed multiple of W greater than both (m+2)B+1 and 2W. The former bound gives an apex greater than one at depth N+1 of the original integer sequence, and the latter keeps adjacent gaps different. The index N can be arbitrarily large with that same replacement size. This asserts an arbitrarily deep failure, not an arbitrarily late *first* failure.

To continue beyond the finite implant, choose even multiples W_n of W with W_n=o(log n) and with every fixed prime dividing W_n eventually (a sufficiently slowly growing primorial suffices). Choose the next entry congruent to 1 mod W_n and within W_n of the previous entry plus log n, starting at a large enough index; a bridging tail with gaps W handles any finite interval before then. The resulting gaps are (1+o(1))log n, and the entries are (1+o(1)) n log n by summation. Each fixed prime eventually divides none of the entries. Even after these additions the earlier failure is immutable by finite propagation. This construction does not impose actual primality or require that no candidate between two entries passed the wheel.

## Replay: an alternating wheel-30 implant

Use the first twelve primes through 37. With the alternating 30/60 tail, the prefix time state enters an exact 16-cycle at t=14; the terminal driver checksum has minimum 79 and maximum 109 on its eventual period. A fixed remote gap 120 therefore gives odd apex values from 11 to 41 (not necessarily every odd value in that interval). At gap index N=74 the checksum is 85 and apex is 35 when using the fixed 120. The final gap index and prime-row depth differ by one.

```js
const primes=[2,3,5,7,11,13,17,19,23,29,31,37];
const g=primes.slice(1).map((a,i)=>a-primes[i]),m=g.length;
const top=i=>i<m?g[i]:(i-m)%2?60:30;
let x=[...g], seen=new Map(), rows=[];
let pre,per;
for(let t=0;;t++){
 const k=(t%2)+"|"+x.join(",");
 if(seen.has(k)){pre=seen.get(k);per=t-pre;break;}
 seen.set(k,t);rows.push(x);
 x=x.map((a,i)=>Math.abs((x[i+1]??(t<2?30:0))-a));
}
if(pre!==14||per!==16)throw Error("period");
const row=t=>rows[t<pre?t:pre+(t-pre)%per];
const S=N=>top(N-1)+30+g.reduce((s,_,i)=>s+row(N-1-i)[i],0);
const cs=Array.from({length:16},(_,k)=>S(30+k));
if(Math.min(...cs)!==79||Math.max(...cs)!==109||S(74)!==85)throw Error("checksum");
for(let N=30;N<=140;N++){
 let A=Array.from({length:N+1},(_,i)=>i===N?120:top(i));
 while(A.length>1)A=A.slice(1).map((a,i)=>Math.abs(a-A[i]));
 if(A[0]!==120-S(N)||A[0]===1)throw Error("apex");
}
```

A proof of the prime claim must therefore use information that distinguishes actual consecutive primes from these admissible but artificially periodic wheel sequences. A finite local cap or positive growth estimate is not that information.
