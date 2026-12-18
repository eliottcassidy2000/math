# The hidden Gilbreath mirror can be decoded without a reset

The [two-reset cap decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/67d62f0520e1935a459b51532e242395b881ba66/abstract-concepts/gilbreath-two-cap-probes-remove-hidden-height-mirror.md) recovers x on old edge (4,1,x,M,1,14). A reset is not needed for this family. **First append 5 and keep the resulting edge. On that new edge append 4 or 6 and read its maximum.** For every integer M≥23, either sequential pair identifies x∈{1,…,M} with no parity or address hint. Furthermore **4 and 6 are the only positive integer choices** for the second append if the first is fixed at 5. The first append is genuine for the [two prime witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/aea89cb1af7fbff0252a39c486b17ae0dc488bca/abstract-concepts/gilbreath-actual-prime-full-last-crossing-regeneration-collision.md); no assertion is made that the second is their next prime gap.

## The sequential separator

The first cap is C=max(x,M−x), and the post-5 edge is
```
(5,1,0,x,M−x, |M−x−1|, ||M−x−1|−14|).
```
The surviving possibilities are x=C or x=M−C, discarding zero and duplicates. Put u=||t−5|−1| for a second append t. After the first three entries of the post-5 edge, the incoming carry is u. For t=4 or 6 this is zero, so the next carry is x. In the larger of a genuine mirror pair it records at least C. In the smaller case, write x<C=M−x. Subsequent carries are C−x, x−1, and |x−1−|C−15||; every one is <C, since C≥12 and |C−15|<C. The earlier carries are ≤6<C, proving the strict test: **the second cap reaches C exactly on the larger branch**.

## Why every other sequential append fails

The following two analytic cases cover M≥60; a short finite test below covers 23≤M≤59. Write u=||t−5|−1|≥1. Include the initial/prefix maximum in every comparison below; it depends on t alone.

1. **4u<M.** Take the distinct mirror heights 2u and M−2u. Put C'=M−3u. At x=2u the next two carries after the prefix are u and C'. The following two are |u−1| and |M−3u−14|, both at most C' because C'≥15. At x=M−2u the first carry after the prefix is C', and the next is |M−5u|≤C'. If M≥5u, the old last two entries for this branch are 2u−1 and |2u−15|, both at most C', so they cannot raise the cap. If M<5u, the third carry after the prefix is C'−1 and the last is |M−5u+14|≤C'. For this last inequality use 4u<M and u≥12. Thus both second caps are the same maximum of C' and the common prefix maximum.

2. **4u≥M.** Take the two central distinct mirror heights x=floor((M−1)/2) and y=M−x. If t≥y then t alone dominates both modified old edges, so the caps agree. Otherwise t≥M/4+6 and u=t−6, with u≤x−1. For either hidden height b∈{x,y}, write v=M−b. The four carries after the prefix are b−u, u+v−b, b−u−1, and |b−v−u+14|. These follow from |b−v|≤2 and v≥15. They are all ≤t: b−u≤t by b≤M/2+1, u+v−b≤u+2, and the last is at most max(16,u)≤t. Thus both second caps are t.

```js
function step(a,t){const b=[t];for(const x of a)b.push(Math.abs(b.at(-1)-x));return b;}
for(let M=23;M<60;M++){
 let success=[];
 for(let t=1;t<=M;t++){
  const C=new Set;
  for(let x=1;x<=M;x++){const e=step([4,1,x,M,1,14],5);C.add(Math.max(...e)+","+Math.max(...step(e,t)));}
  if(C.size===M)success.push(t);
 }
 if(success.join()!=="4,6")throw Error(M);
}
```
For t>M the second cap is always t. The decoding is thus a property of the changing edge, not a disguised repeat measurement of the old edge.

## Comparison with other reads

The [noisy reset tree](https://github.com/eliottcassidy2000/abstract-structures/blob/92eee73578e93e1bb408001049c6583eeca8acc3/abstract-concepts/gilbreath-adaptive-noisy-cap-worst-case-and-early-stop.md) allows repeated access to one state and handles adversarial lies; the sequential proof above assumes two correct reports. The [anchored cap-four clock](https://github.com/eliottcassidy2000/math/blob/779d62f24d013d275d1a0890bd34c975b45e564a/research/ramanujan-gilbreath-anchored-cap-four-exact-wall-clock_20261215.md) gives a different low-cap dynamical contraction without naming a hidden height. The [marked Neményi transport](https://github.com/eliottcassidy2000/math/blob/bbd1f740f3e7ae1df01318afaa00055343e28a32/research/hardy-nemenyi-marked-pentagon-tournament-compression-forest.md) is another example where replacing sequential transport by reset observations changes what is measured. Here the geometry is the concrete absolute-difference fold, and the decoder is not a general cap-regeneration theorem.
