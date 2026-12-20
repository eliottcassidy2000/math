# The top positive-gap height has an exact Lucas wheel

Let H>=2 cap the positive integer half-gaps in a finite cone. Its largest possible positive-depth entry is H-1. By the [full-cone extremal theorem](https://github.com/eliottcassidy2000/math/blob/57541ac7215326b926a893e9b6622d48340fb0d0/research/shannon-gilbreath-cap-extreme-full-cone-certificate.md), a cone of depth n>=1 reaches H-1 precisely when its raw half-gap word takes only the values 1 and H, and the XOR of its H-indicators over the Lucas positions of row n is one.

Indeed the first difference row lies in [0,H-1]. If its cone attains the cap, every first-row entry is 0 or H-1 (at depth one use the single entry directly). A jump of H-1 has parents 1,H; there is a jump because an all-zero first row cannot produce H-1. Every other first-row zero propagates that alphabet along the original tape. After rescaling, the first differences are adjacent XOR on the raw indicators; applying the remaining differences gives the Pascal XOR on the raw word. This is the exact algebraic counterpart to the separator at [Rule 172's chamber clock](https://github.com/eliottcassidy2000/math/blob/ca73c160405aea526d26459d14002f0c8195a4ef/research/fermat-rule172-exact-chamber-stopping-time.md): here allowed pieces are wheel paths and their decisive read is a linear stencil, not a stopping time.

## A 105-wheel upper bound for actual prime cones

For sites greater than 7, use the units of 105 as states in half-gap coordinates. The allowed jumps are 1 (label 0) and H (label 1), reduced modulo 105. Translations do not change the word. If 3 does not divide H, the earlier [mod-15 argument](https://github.com/eliottcassidy2000/math/blob/196765339d74eacf4507e876af4ad38078d6b731/research/littlewood-gilbreath-cap-six-extreme-cooling-mod-fifteen.md) eliminates H-1 from depth two. For the 34 nonzero residue classes divisible by 3 the entire directed graph on units is acyclic. The exact *last* depth admitting a top-height word on this wheel is:
```
2 : 6,21,36,51,66,81,96
3 : 3,9,12,18,24,27,33,39,42,48,54,57,63,69,72,78,84,87,93,99,102
4 : 15
6 : 90
7 : 30,45,60,75
```
The flow cutoff is not just maximum walk length: for instance, in class 60 there are walks of length 11 but the last active apex has depth 7. In particular, for H not divisible by 105, H-1 is gone by depth 8 in every such prime cone. This claims neither the realization of each surviving modular word on actual primes nor anything about the wall at 2.

```js
const ok=x=>x%3&&x%5&&x%7;
function odd(w){
  while(w.length>1)w=w.slice(1).map((v,i)=>v^w[i]);
  return w[0];
}
const bins={};
for(let h=3;h<105;h+=3){
  let best=0;
  function dfs(x,w){
    if(w.length>11)throw Error('unexpected longer walk or cycle');
    if(w.length>=2&&odd(w))best=Math.max(best,w.length-1);
    for(const [b,g] of [[0,1],[1,h]])
      if(ok((x+g)%105))dfs((x+g)%105,[...w,b]);
  }
  for(let x=1;x<105;x++)if(ok(x))dfs(x,[]);
  (bins[best]??=[]).push(h);
}
console.log(bins);
```

## Arbitrary depth, without enumerating Lucas positions

On any finite residue wheel, let A and B be the transition matrices for the two labeled jumps 1 and H. Set Q=A+B and R=A-B; retain both labeled transitions even when they have the same endpoints. Let F_n be the ordered product of n+1 matrices that uses R at the Lucas positions of row n and Q elsewhere. Then
```
F_0 = R,
F_(2^k+r) = F_r Q^(2^k-r-1) F_r,   0<=r<2^k.
```
The Lucas mask in each half is the same mask of row r, with the unselected remainder of the first half contributing the middle power. The edge-count matrix for active top cones is (Q^(n+1)-F_n)/2; the row and column retain start and end phases. This can be evaluated by binary recursion and reusable powers of Q. It is counting marked wheel paths, not sampling primes.

## Exact limitation of uniform cooling of the top height

For the word (1,H,...,H) with n copies of H, the apex equals H-1 at every n>=1. Its half-gap offsets are {0,1,1+H,...,1+nH}. This template is *all-prime-admissible* if and only if every odd prime at most n+1 divides H, and, when n+2 is an odd prime, H is not 1 modulo n+2. For a prime dividing H the offsets occupy just two classes; for any other prime at most n+1 the displayed progression already exhausts it. At p=n+2 with H nonzero mod p the progression misses exactly 1-H, which must not be filled by the extra zero. When H is zero mod p it is already admissible there. For primes above n+2 there are too few offsets, and full gaps are twice the offsets, so the 2-wheel imposes no extra restriction. Thus for n>=2 one can always choose H equal to the odd primorial through n+1 or twice it. Under prime tuples and standard CRT guards for intervening composite sites, these templates would occur as consecutive-prime blocks. The price is a growing cap, not a counterexample to any fixed-cap theorem or to Gilbreath.
