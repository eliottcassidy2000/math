# Rare odd drivers give a two-state critical clock even in a dense bank

[Random reset atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-random-driver-renewal-and-finite-reset.md) · [Smooth-bias law](https://github.com/eliottcassidy2000/math/commit/d3e673778f1084952066cf2ec8b4be0aaf10941b) · [Jagged but uniformly positive bank](https://github.com/eliottcassidy2000/abstract-structures/commit/40012b4ebcc1f0bda60eac7c97bc98386a426414).

At each step choose an even driver uniformly from [0,C] with probability 1−epsilon, or an odd driver uniformly with probability epsilon, independently in time. C≥2. The bank has order C available drivers even as epsilon tends to zero, but if C epsilon converges to lambda in (0,infinity), the limit is a marked two-state parity clock, not the uniformly positive law with a deterministic time rescaling.

## Exact pair law

Observe two consecutive sites on one parity rail, so their distance is two. They keep that distance until a driver hits their midpoint. Their common parity p flips on every odd driver unless they absorb. Let M_e,M_o be the counts of even and odd driver values and put alpha=(1−epsilon)/M_e, beta=epsilon/M_o. The midpoint lies strictly inside the cap. An even-rail pair (p=0) absorbs with probability beta and flips to odd with probability epsilon−beta. An odd-rail pair (p=1) absorbs with probability alpha and flips to even with probability epsilon. Consequently for 0<epsilon<1 the exact means satisfy
```
t_1 = 2/(alpha+beta),
t_0 = 1/epsilon + (1−1/M_o)t_1.
```
Indeed the mean equations are epsilon t_0−(epsilon−beta)t_1=1 and −epsilon t_0+(epsilon+alpha)t_1=1. Their sum gives the formula.

With C epsilon→lambda>0, time divided by C converges to absorption after continuous-time parity flips at rate lambda, and killing at rate 2 only on the odd rail. If z≥0 and Delta=z²+(2lambda+2)z+2lambda, the Laplace transforms for even and odd starting rails are, respectively,
```
2lambda/Delta,     2(z+lambda)/Delta.
```
These are unequal for every z>0. The scaled means tend to 1+1/lambda and 1. In the slower regime 0<epsilon=o(1/C), the odd-rail law on time scale C instead tends to an exponential of rate 2, but its mean still tends to 1 on that scale. During its first departure from the odd rail, switching before killing occurs with probability epsilon/(epsilon+alpha)→0. Those rare runs carry a nonvanishing part of the mean because their even-rail wait lasts order 1/epsilon. This gives a sharp failure of uniform integrability; setting epsilon exactly zero would give odd-rail mean asymptotic to C/2. Starting even, the law on time scale 1/epsilon tends to exponential rate 1: the first odd draw takes that time, directly hits with probability 1/M_o→0, and the following odd-rail absorption is O_P(C) except with probability tending to zero.

## All finite interval sizes and a wide-entrance limit

Work inside [0,C], which is invariant. A state consists of cardinality n and parity p, since translating the lower endpoint by an even amount changes none of the relative interior driver counts. If the lower endpoint is a and j=e−a is strictly between 0 and 2(n−1), the new cardinality is
```
n−min(ceil(j/2), ceil((2(n−1)−j)/2)).
```
The new parity is (a−e) mod 2. This just counts the reflected pairs lost on the smaller side; exterior and endpoint drivers preserve cardinality.

For fixed n on scale C and C epsilon→lambda, the limiting generator has a parity flip at rate lambda and a size jump of rate 2 per interior j≡p mod 2, with target given by the formula and parity unchanged. Coincident jump targets have their rates added. Interior odd-driver jumps have probability O(n epsilon/C) per step and vanish on this scale. Finite-state transition convergence gives a proper limiting absorption law, since even moves shrink each state with n≥3 and an odd-rail pair can then absorb, with flips possible at positive rate.

The same generator has an entrance limit from n→infinity for each starting parity, and any n_C→infinity within the cap converges to it. To justify this last passage, in a size band [u,2u] with u≥16, a constant fraction of its O(u) central relative drivers are even and cut the size by a constant fraction. Their probability is at least c u/C, regardless of location or parity. A bounded number of such jumps exits the band, giving a uniform O(C/K) mean time to reach size ≤K after summing dyadic bands. Overshoot cannot put the size below K/2, because the image of one fold has at least half the original sites. The chance of an odd draw before or at entry is O(1/K) at critical scaling, by summing the conditional probability epsilon over the stopping time. Thus the parity stays at its starting value up to this entrance with probability tending to one as K grows.

For each fixed parity the finite-size reset times are stochastically increasing in n: use nested entrance intervals with the same lower endpoint and the same drivers and note that images remain nested. This passes to the limiting generator. The laws are tight uniformly because the descent to a bounded size has bounded scaled mean and finitely many states in that remainder have bounded mean on the scale C under critical scaling. One way to see the latter is to choose a fixed horizon where each finite limiting chain has absorption probability ≥1/2, then use finite transition convergence and iterate the bound. The wide-entrance process is now squeezed between initial sizes floor(K/2) and K, up to an O_P(1/K) initial delay and an O(1/K) parity error. Let K grow to obtain the stated entrance limit.

This is a deliberate near-parity-degenerate iid bank. It neither presumes prime-gap randomness nor contradicts results assuming a uniform positive lower bound on every site's probability.

Replay: 10,725 cap/entrance cases independently check the exact cardinality and parity transition counts.
```js
let cases=0;
for(let C=2;C<=50;C++)for(let a=0;a<=C-2;a++)for(let n=2;a+2*(n-1)<=C;n++){
 const I=Array.from({length:n},(_,i)=>a+2*i);
 const actual=new Map,p=a%2;
 for(let e=0;e<=C;e++){
   const m=new Set(I.map(x=>Math.abs(x-e))).size,K=[e%2,m].join(',');
   actual.set(K,(actual.get(K)??0)+1);
 }
 const theory=new Map;
 for(let e=0;e<=C;e++)theory.set([e%2,n].join(','),(theory.get([e%2,n].join(','))??0)+1);
 for(let j=1;j<2*(n-1);j++){
   const m=n-Math.min(Math.ceil(j/2),Math.ceil((2*(n-1)-j)/2)),e=(a+j)%2;
   const A=[e,n].join(','),B=[e,m].join(',');
   theory.set(A,theory.get(A)-1);theory.set(B,(theory.get(B)??0)+1);
 }
 if([...actual].some(([k,v])=>theory.get(k)!==v))throw Error('parity states');
 cases++;
}
console.log(cases);
```
