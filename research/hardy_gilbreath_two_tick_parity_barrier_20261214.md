# A two-tick parity barrier cools the whole opposite rail

The [two marked return lanes](https://github.com/eliottcassidy2000/abstract-structures/blob/456a12c655661f00436c99e8fa3bf75762f68618/abstract-concepts/gilbreath-dominant-pulse-cooled-return-lanes.md) resolve hot debts and winners near a dominant gap under a size guard. For height alone, there is a complementary result: every odd inward lane is uniformly bounded at each even depth, without requiring any dominant gap or tracking its Pascal impulse.

For a real tape a, let D denote adjacent absolute difference. For every depth 2k≥2 and legal left endpoint i,
```
(D^(2k)a)_i ≤ max_(0≤j<k) |a_(i+2j+2)−a_(i+2j)|.
```
In particular, if at some row the entries of one parity lie in an interval of width B, all cells on that marked parity at every later even depth have heights at most B, irrespective of the other parity. A pulse at even index thus cannot lift any odd-indexed cell above B at even depth, provided the odd base rail meets the width bound. There can be arbitrarily many pulses and arbitrarily long rows; no condition on their size enters.

**Proof.** The reverse triangle inequality gives
```
||x−y|−|y−z|| ≤ |x−z|.
```
It proves the claim at depth 2. On the resulting nonnegative row the same two-tick operation at i is bounded by the larger of the values at i and i+2. Iterate this maximum along the marked rail for the displayed cone bound. No signed-branch hypothesis is required.

**Exact binary quotient in an arithmetic lattice.** Suppose every base input is in a+B·Z for some B>0, and one parity's inputs lie in {a,a+B}. Compress that parity to bits b_j. After 2k steps the heights on the same parity, divided by B, are exactly the k-fold adjacent XOR difference of b, independent of all opposite-parity integer marks. Indeed for endpoints a+B·b_j and a+B·b_(j+1), their two-tick difference is 0 if they agree and B otherwise: there is no lattice point strictly between them, hence the reverse triangle bound is attained. After the first step all differences are multiples of B, so repeat at every two ticks. This gives a half-rate Pascal rail (the usual Rule 90 stencil after recentering) inside an otherwise unbounded integer tape.

The lattice condition matters for the exact decoder: with endpoints 0 and B and middle value B/2 the two-tick output is 0 rather than B. The height bound still holds. The same identity gives a winner shortcut in a marked cone: the sign of |x−y|−|y−z| is the sign of (x−z)(x+z−2y), including ties. It uses a midpoint comparison as well as the endpoint order, so the cap alone does not recover the winners.

This is an exact finite or infinite tape theorem. It gives no width bound on either parity of the actual anchored prime-gap row, does not control odd depths, and does not imply the prime-3 wall persists. The source return-lane theorem retains additional winner and debt information that this cap forgets.

**Replay:** 588,494 direct cone comparisons and 147,451 exact binary rail comparisons against the unconstrained full absolute-difference triangle.
```js
let seed=20261214, tested=0, exact=0;
function rng(m){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%m;}
for(let trial=0;trial<1600;trial++){
 const n=5+2*rng(31), B=1+rng(30), a=3-rng(7),p=rng(2);
 const binary=trial%2===0;
 const row=Array.from({length:n},(_,i)=>binary?a+B*(i%2===p?rng(2):rng(401)-200):rng(101)-50);
 const first=row.slice();let r=row,cap=first.map((x,i)=>i+2<n?Math.abs(x-first[i+2]):0),bits=first.filter((_,i)=>i%2===p).map(x=>(x-a)/B);
 for(let t=1;t<n;t++){
  r=r.slice(1).map((v,i)=>Math.abs(v-r[i]));
  if(t%2)continue;
  const k=t/2;
  for(let i=0;i<r.length;i++){
   const b=Math.max(...Array.from({length:k},(_,j)=>cap[i+2*j]));
   if(r[i]>b)throw Error("cap");tested++;
  }
  if(binary){
   bits=bits.slice(1).map((b,i)=>b^bits[i]);
   for(let i=p,j=0;i<r.length;i+=2,j++){
    if(r[i]!==B*bits[j])throw Error("commutation");exact++;
   }
  }
 }
}
console.log({tested,exact});
```
