# Exact first complete rung of the e=2 perfect-rotation timer

Dec 21. This corrects the terminal live-block identification in [the recurring e=2 timer](shannon-perfect-rotation-e2-ordinary-countdown-affine-binary-carry.md) using [Euler's last-block delay](euler-e2-timer-last-block-delay-and-carry-clock.md), and gives the exact first complete type for every T≥2, p≥5. Here ordinary Aut is iterated, with the seed numbered zero.

Let F=AGL₂(F_p), J the complete ramp companion, and P_h the binary deposited-block phase group. At rung T+2 the last live group is L₁=F_p²⋊F_p^×, **not** F. It has trivial center but is not complete: its next ordinary Aut is F, by characteristic translations, the scalar normalizer GL₂, and principal cocycles by inversion. Existing full blocks normalize before this final one joins, so at rung T+3 the group is exactly J×(F^T⋊P_T).

## Closed digits for P_T

Index c_i(T) by orbit size 2^i in the factor-permutation group P_T; its orbit group is the usual Sylow-2 subgroup of S_(2^i). At each deposit step the old pair at a position merges, and one new singleton arrives:
c'_0=1+(c_0 mod2),
c'_i=(c_i mod2)+floor(c_(i−1)/2).
The counts remain 0,1,2. Euler's deposit clock gives the arrival times for size 2^i as 2^i j+i, j≥1, and the outgoing merge times as 2^(i+1)j+i+1. Thus the exact digits directly from T are
 c_i(T)=max(0,floor((T−i)/2^i)) − 2 max(0,floor((T−i−1)/2^(i+1))).
Only i≤floor(log₂T) need be examined.

## Exact no-deposit carry latency

Starting at these digits, subsequent ordinary Aut has no new deposit: it just normalizes the existing permutation group. The exact update is c_i'=(c_i mod2)+floor(c_(i−1)/2), with no extra 1 at zero. Normalizing merges two same-sized orbits and nothing else. An index with c_i=2 emits its only carry in round 1. An index with c_i=1 emits a carry one round after receiving one, if it ever receives one. An index with c_i=0 never emits a carry. This is proved by induction from the least significant position: each receives at most one carry from below; an initial 2 sends immediately and can retain at most one new unit afterward, so can never send twice.

It follows that the exact number δ(T) of no-deposit normalization steps before no digit equals 2 is
 δ(T)=max_{i:c_i(T)=2} (1 + length of the consecutive run of original 1's immediately above i),
 with empty maximum 0.
A run ends at the first 0, first 2, or missing digit. A second 2 starts its own chain in round 1, never lengthens the lower chain, which explains why count of twos alone is insufficient.

The first complete rung is therefore exactly
                 **T+3+δ(T)**.
Before T+2 the center is nontrivial. Rung T+2 is incomplete because the scalar affine block L₁ has a genuine larger ordinary Aut. At every subsequent rung the exact ordinary group is J×(F^T⋊P); it is complete iff P is self-normalizing, which is exactly no duplicate orbit sizes. This follows from the rank-one-image block normalizer proof in the recurring timer note. Any duplicate produces a noninner swap pair. Conversely each Sylow-2 orbit is self-normalizing, and distinct sizes cannot permute. The final complete group is J×(F^T⋊P_fin), where P_fin is the product of the transitive Sylow-2 groups on the distinct binary place values of T.

Examples:
T | digits (least significant first) | delta | first complete
2 | 2 | 1 | 6
3 | 11 | 0 | 6
4 | 21 | 2 | 9
5 | 12 | 1 | 9
6 | 201 | 1 | 10
7 | 111 | 0 | 10
8 | 211 | 3 | 14
9 | 121 | 2 | 14
10 | 202 | 1 | 14
11 | 1101 | 0 | 14
16 | 2111 | 4 | 23
31 | 11111 | 0 | 34
32 | 21111 | 5 | 40

In particular T=2^a−1 has no carry delay, whereas T=2^a has delay a, attaining the corrected worst-case bound 1+floor(log₂ T) after the first centerless rung. To see these digit patterns from the closed formula, for T=2^a−1, i<a, the quotient floor((T−i)/2^i) is odd and its remainder is nonzero except at i=0 where the quotient is odd anyway. For T=2^a, c_0=2, and every 1≤i<a has odd quotient since 0<i<2^i (including i=1). The higher positions are zero. Thus δ(2^a)=a.

## Exact replay
```js
let c=[0],checks=0;
for(let T=1;T<=100000;T++){
 let n=Array(c.length+1).fill(0);
 for(let i=0;i<c.length;i++){n[i]+=c[i]%2;n[i+1]+=c[i]>>1;}
 n[0]++;while(n.length>1&&!n.at(-1))n.pop();c=n;
 for(let i=0;i<c.length;i++){
  const z=Math.max(0,Math.floor((T-i)/2**i))-2*Math.max(0,Math.floor((T-i-1)/2**(i+1)));
  if(z!==c[i])throw Error('digit');
 }
 let d=c.slice(),t=0;
 while(d.includes(2)){
  let z=Array(d.length+1).fill(0);
  for(let i=0;i<d.length;i++){z[i]+=d[i]%2;z[i+1]+=d[i]>>1;}
  d=z;t++;
 }
 let f=0;for(let i=0;i<c.length;i++)if(c[i]===2){let j=i+1;while(c[j]===1)j++;f=Math.max(f,j-i);}
 if(t!==f)throw Error([T,t,f]);checks++;
}
if(checks!==100000)throw Error(checks);
```

## Relation to the requested fourth operation
The old [f/g tetrahedral arithmetic](../05-knowledge/results/f_g_tournament_platonic_three_to_five_20261208.md) makes the signed mixed term indispensable to recovering marked inputs. [Our exact two-rail reset](shannon-seam-two-counter-blind-reset-splitting-and-serial-order.md) distinguishes a split boundary from a proper subgroup of the same size. This countdown adds a new, actual ordinary-group distinction: a centerless scalar affine block is not yet a complete block. Counting both as "one centerless module" gives the wrong first complete rung. The exact fourth read of rank-one image geometry recovers the named affine blocks, and the next ordinary normalizer is the true binary carry. As in [Recamán's landing rule](../05-knowledge/results/recaman_852655_landing_gates_20261201/README.md), a first hit and the subsequent completion are different events.

Scope: exact first complete rung for e=2, p≥5, T≥2. The e=3 and tall branches require separate group calculations. This gives an explicitly closed arithmetic stopping time, not a universal machine compiler.
