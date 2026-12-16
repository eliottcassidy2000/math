# An optimal eight-flip quartic resonance, and an unavoidable even payment

This is the sparse, growing-width regime of the [quartic spacing resonance](https://github.com/eliottcassidy2000/math/blob/7509a43dcec06066f8bdd04c322fdaa30fab435b/research/gilbreath-two-slab-quartic-resonance-integral-cutoff.md). It complements the [large-separation minimum](https://github.com/eliottcassidy2000/math/blob/4dfb0df76068e04d23e608d23eff8892480f4012/research/gilbreath-separated-slab-prouhet-minimum-support.md), not the fixed eight-slot bank.

## Exactly eight flips, carrying a cubic-size payment in the reflection span

Take distinct integers a,b≥2, set L=a+b+1 and D=2(a+1)(b+1)−1. The slabs are [0,L] and [D−L,D], at start separation D−L. In the left slab add {0,L}, remove {a,b}; in the right use precisely the reflected move n↦D−n. All eight sites are distinct, each slab preserves its quota, and the aggregate binomial moments of degrees 0–3 vanish. The quartic payment is exactly

    ab(D−a)(D−b)/6.

Proof: the left raw moments A_0,A_1,A_2 are (0,1,D); hence the degree-two centered sum about D/2 vanishes. Reflection makes the odd centered moments vanish. For the quartic, let x_n=(D/2−n)^2; the equality x_0+x_L=x_a+x_b gives x_0²+x_L²−x_a²−x_b²=2(x_0−x_a)(x_0−x_b). Double this for reflection and divide by 24 to convert to the fourth binomial moment. The chosen a,b guarantee D>2L. When a and b grow comparably, L is of order √D and the quartic payment is asymptotic to D³/12, using just eight flips. In terms of slab-start spacing the leading constant is unchanged.

Eight is optimal even without any slab restrictions. Seven or fewer distinct ±1 changes with net zero permit at most three positive and three negative sites. The first three power sums determine such a multiset by Newton's identities. So it cannot pay a nonzero quartic.

## No eight-flip bank anywhere can pay an odd quartic

Write the monic root polynomials of the four added and four deleted sites as P,Q. The lower constraints fix e_1,e_2,e_3, so P−Q=K is a constant. Newton's fourth identity and the conversion to binomial moments give K=−6·(quartic payment), so P and Q agree mod 2. Each splits mod 2 into powers of X and X−1. They therefore have equal counts of each root parity. Choose a root of P in a parity class represented at least twice in Q: evaluating Q there gives a multiple of 4. Hence 4|K and the quartic payment is even. This obstruction is independent of widths, placement, reflection, and quotas. An odd requested grade-four residual needs at least ten flips, not just a shift of an eight-flip template.

## Replay

```js
const c=(n,k)=>{let r=1n;for(let j=1n;j<=BigInt(k);j++)r=r*(n-j+1n)/j;return r};
let tested=0;
for(let a=2n;a<45n;a++)for(let b=a+1n;b<=60n;b++){
  const L=a+b+1n,D=2n*(a+1n)*(b+1n)-1n;
  const u=[[0n,1n],[L,1n],[a,-1n],[b,-1n]], w=[...u,...u.map(([n,s])=>[D-n,s])];
  const m=k=>w.reduce((v,[n,s])=>v+s*c(n,k),0n);
  if(new Set(w.map(([n])=>n)).size!==8 || [0,1,2,3].some(k=>m(k)!==0n) ||
     6n*m(4)!==a*b*(D-a)*(D-b) || m(4)%2n)throw Error("wrong jet");
  tested++;
}
console.log(tested); // 1591
```

This is a designed frozen-sign move, not a claimed match on the existing decic chart.
