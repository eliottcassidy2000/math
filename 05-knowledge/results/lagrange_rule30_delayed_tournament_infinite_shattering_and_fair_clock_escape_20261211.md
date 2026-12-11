# Infinite binary reads and quantitative clock escape in the delayed Rule 30 tournament

**Proved.** In the bare infinite [order-t+2 Rule 30 tower](https://github.com/eliottcassidy2000/math/commit/37af9ea8962de83ceb76fc70da29c7f01ad2720e),
an unbounded diagonal clock provides arbitrarily large banks of vertices
whose out-neighborhoods realize **every** binary pattern on infinitely
many later vertices. The patterns are exactly balanced in chronological
density on a marked bank. The single-1 seed has this property, as does
a fair unknown left tape almost surely. For the latter there is also
the uniform escape bound

    Pr(P_n≤P) ≤ (1−2^(−P−1))^floor(n/(2P+1)),

at each dyadic cap P, where P_n is the common period through address n.
In particular liminf P_n/log_2 n≥1 almost surely. This bound applies
at growing caps; it is weaker than the sharp fixed-cap tails where
full pair-graph enumerations are already available.

## 1. A vertex at a doubling is an independent read

Use the diagonal quantities X_i(t)=R_t(t−i) as in the
[intrinsic dyadic end algebra](lagrange_rule30_delayed_tournament_intrinsic_dyadic_end_algebra_20261211.md).
The period P_i of the whole prefix 0,...,i either equals P_(i−1)
or is double. If it doubles, the new bit satisfies
X_i(t+P_(i−1))=1−X_i(t) while every older bit is unchanged.
Therefore on each previous time-phase atom, exactly half of the
new atom extensions give each value of X_i. In chronological
frequency, X_i is a fair bit independent of the entire previous
prefix state.

Select only addresses of doublings. By induction every k of these
addresses read a uniform k-bit vector on the future time-phase
space: each new read halves **every** old event, not just the
events given by the preceding selected bits. At the tail vertices
the bit X_i(j−1) is exactly the direction of the spoke i→j.
Consequently all 2^k adjacency words occur on infinite sets,
each of natural density 2^(−k). If the common period is finite P,
the largest such infinite-pattern bank has size log_2 P:
the Boolean algebra has only P atoms, and choosing all the
doubling addresses attains this limit. In the unbounded case it
is infinite, and this persists after any finite vertex deletion.

This proves the presence of every finite bipartite orientation
pattern between suitable two vertex sets (ignoring arcs internal
to the sets), but does not bound the simultaneous internal
orientations. In particular it does not say the tower is a
random tournament.

## 2. The fastest-path derivative

On the virtual time-zero input x the moving-frame update is

    (F x)_i=x_i XOR (x_(i−1) OR x_(i−2)).

Compare two initial words differing only at j and follow the
fastest possible right-moving discrepancy. At time t it can be
at j+2t but never farther. On the next step, its derivative
at j+2t+2 is multiplied by 1−(F^t x)_(j+2t+1). Indeed the latter
is the other input to the OR, and the two tapes agree there.
Thus the exact derivative of (F^P x)_(j+2P) in the initial
bit x_j is

    product_(0≤t<P) [1−(F^t x)_(j+2t+1)].

The branch used to compute the product can take x_j=0; the gate
values are unaffected by flipping x_j. Each gate is triangular
and left unchanged in its own leading term:
(F^t x)_k=x_k XOR a function of the inputs with indices <k.
The gate indices j+1,j+3,...,j+2P−1 are strictly increasing,
so for fair initial bits these P gate values are independent
fair bits even after fixing the prefix before j and taking x_j=0.
The product is therefore one with conditional probability 2^(-P).

On that event exactly one of the two choices of x_j violates
the period-P equation (F^P x)_(j+2P)=x_(j+2P). Under fair bits
that choice has probability 1/2. Revealing a block of 2P+1
new bits thus gives conditional probability at least 2^(-P−1)
of breaking the cap, for every earlier prefix. Repeat on
disjoint successive blocks to get the stated estimate.
For independent biased bits lying in [b,1−b], the same argument
gives b^(P+1) in place of 2^(-P−1).

Choose the largest dyadic P at most (1−eta)log_2 n. The upper
bound is summable in n for fixed eta>0. Almost surely, eventually
P_n>P, hence P_n≥2P>(1−eta)log_2 n. Let eta decrease through
positive rationals. This is a lower bound on typical growth,
not a sharp growth law or an assertion that any remaining finite
nonconstant end exists. It complements the
[exact cap-128 prefix survival theorem](https://github.com/eliottcassidy2000/math/commit/825daf7fcca6d06e69d3a76971cd7cc365da2db5).

## Replay

Audit the fastest-path derivative on 266,560 pairs of finite
inputs with 52 fixed-prefix/period settings. Independently list
all doubling-read patterns over the prefix orbits of the 1,024
ten-bit inputs (163,112 sampled orbit states).

```js
const F=(x,m)=>(x^(x<<1n|x<<2n))&m;
const get=(x,i)=>Number((x>>BigInt(i))&1n);
function leap(x,m,P){for(let t=0;t<P;t++)x=F(x,m);return x}
let tested=0,derivatives=0;
for(const P of [1,2,4,8])for(let base=0;base<(P===8?4:16);base++){
 const j=5,i=j+2*P,m=(1n<<BigInt(i+1))-1n,bit=1n<<BigInt(j);
 let active=0,bad=0;
 for(let s=0;s<2**(2*P);s++){
  const x=1n+2n*BigInt(base)+(BigInt(s)<<BigInt(j+1));let y=x,prod=1;
  for(let t=0;t<P;t++){prod&=1-get(y,j+2*t+1);y=F(y,m)}
  const yy=leap(x|bit,m,P),A=get(y,i)^get(yy,i);
  if(A!==prod)throw Error("leading derivative");
  active+=A;
  bad+=(get(y,i)^get(x,i))+(get(yy,i)^get(x,i));
  derivatives++;
 }
 if(active!==2**P||bad<active)throw Error("unfair escape count");
 tested++;
}
let patterns=0;
function period(x,i){const m=(1n<<BigInt(i+1))-1n,p=[];let y=x&m;
 do{p.push(y);y=F(y,m)}while(y!==p[0]);return p;
}
for(let s=0;s<1024;s++){
 const x=1n+2n*BigInt(s),I=[];let old=1;
 for(let i=1;i<=10;i++){const p=period(x,i);
 if(p.length>old)I.push(i);
 if(I.length&&p.length!==2**I.length)throw Error("period size");
 const S=new Set(p.map(state=>I.map(j=>get(state,j)).join("")));
 if(S.size!==p.length)throw Error("cube read");
 patterns+=p.length;old=p.length;
 }
}
console.log({tested,derivatives,patterns});
```
