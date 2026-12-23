# Complete lexicographic ranking of the all-odd three-defect sector

2026-12-23. The earlier global runner-up theorem located {1,1,r-5}. The local exchange proof [19cebb9](https://github.com/eliottcassidy2000/math/commit/19cebb9387d08a7f11f431b4cfd6098bd09e6586) can be pushed considerably further: every distinct sorted all-odd triple is strictly ordered by ordinary lexicographic order, smaller first. No residue enumeration and no unresolved ties anywhere *within this sector*. This is stronger than selecting just the highest three-defect fiber.

Fix b>=3 and even r>=6. Sort positive odd i<=j<=k, with i+j+k=r-3. Write N=r-2 and use the normalized odd sequence h_n=a+delta_n=a+E s^n-B t^n with a>0 and delta_n>0, as in the previous proof. The score is
  H(i,j,k)=h_i h_(N-i)+h_j h_(N-j)+h_k h_(N-k)-h_i h_j h_k/rho.
The constant and positive scale removed from the original trace are identical across all these triples.

## Uniform bounds
For every odd n>=1 and radix b>=3,
  0<delta_(n+2)<.063 delta_n, delta_n/a<18, a/rho<.125.
For b=3,4 these follow from the exact brackets in 19cebb9: B/E<.12, s<.235, t<s, h1/a<19 and h1/rho<.125. In fact
  delta_(n+2)/delta_n <= s^2 / [1-(B/E)(t/s)^n] < .235^2/.88 < .063.
For b>=5 the bound on B/E times (t/s) from that proof gives
  (B/E)(t/s)^n <= (1-.9/b)^2(1+.5/b) < 1-1/b,
and s<=b/C<=1/(5b). Hence the ratio is <1/(25b)<=.008. Also a>1/(b+1), h1<=2/(b+1)+4/(5b), so h1/a<3. The remaining a/rho bound is immediate from h1<1/2 and rho>C.

A second bound, h1 h3<rho a, holds throughout: at b>=5, h1<1/2 and rho a>C/(b+1)>1; b=4 uses h1<.78,h3<.211,a>.206,rho>35; b=3 uses h1<1.365,h3<.147,a>.073,rho>10.99.

## Lexicographic dominance of distinct smallest gaps
Let h_*=a, and set baseline H_*=3a^2-a^3/rho. For a triple with smallest gap i and no more than one gap 1, independently replace each of the six h factors by a, then increase the three primary factors and the three complementary factors to their true values. At any point the derivative with respect to a primary factor is >=a-h1 h3/rho>0: among the two other primary factors at most one has index 1. Derivatives with respect to complementary factors are positive as well. If the first factor h_i alone is increased from its baseline, its derivative is a-a^2/rho. We obtain
  H(i,j,k)-H_* >= a(1-a/rho) delta_i > .875 a delta_i.
The exceptional triple with two gaps 1 is already the unique optimum by local exchanges, so needs no bound here.

Now any competitor with smallest gap at least i+2 has all six indices at least i+2 (the complementary index is the sum of the other two plus one). Every factor lies in [a,a+.063 delta_i], and the negative cubic term is at most -a^3/rho. Consequently
  H(comp)-H_* <= 6a(.063 delta_i)+3(.063 delta_i)^2
              < [6*.063+54*.063^2] a delta_i
              < .593 a delta_i.
The strict separation is uniform regardless of how large the other gaps are. It leaves at least .282 a delta_i between all triples with smaller minimum i and their rivals with larger minimum.

## Equal minimum
Fix the smallest gap i. For two sorted triples with the same i but different j, repeatedly move two units from the larger of the two competing second-gap values to its third gap. The strict local exchange theorem (19cebb9) applies because the donor is odd and at least 3, and its recipient is at least as large. This decreases j and increases k while the fixed i is unchanged and ordering remains valid. Thus smaller second gap strictly wins. Combined with the previous section, the exact trace ranking is lexicographic over the entire sorted all-odd locus.

In particular within this locus the leading triples for sufficiently large widths are {1,1,r-5}, {1,3,r-7}, {1,5,r-9}, ... until j would exceed k, then the row i=3 begins. Every distinct unordered triple has a distinct fiber value, with multiplicity coming solely from rotations/reflections and complement in this sector. This does not rank mixed-parity triples or noncentral targets relative to lower all-odd triples, so it is not yet a full fiber-spectrum theorem.

## Replay
An independent BigInt run checked 789,208 sorted odd triples over b=3..30 and even r=6..200. Every lexicographically consecutive score strictly decreased. For b=3..20 and even r=10..120, 109,566 non-optimal all-odd triples independently confirmed the second all-odd location {1,3,r-7}. The proof above covers all parameters.

```js
for(let b=3;b<=30;b++){
 let C=1n;for(let j=1;j<=b;j++)C=C*BigInt(2*b-j)/BigInt(j);
 let L=BigInt(2*b-1),K=C*BigInt(b-1)/BigInt(b+1);
 let g=[-L-1n,C-K+2n*L,C*(C-K-L-1n)+2n*K-L*(L+1n)];
 for(let n=3;n<=200;n++)g.push(C*g[n-1]+(C+L)*g[n-2]-(C*L-K)*g[n-3]);
 for(let r=6;r<=200;r+=2){let prev=null;
  for(let i=1;i<=r-3;i+=2)for(let j=i;j<=r-3-i;j+=2){
   let k=r-3-i-j;if(k<j)continue;
   let H=g[i]*g[r-2-i]+g[j]*g[r-2-j]+g[k]*g[r-2-k]-g[i]*g[j]*g[k];
   if(prev!==null&&prev<=H)throw Error("lex");
   prev=H;
  }
 }
}
```

## Structural translation
The stability margin is a literal hierarchical digit: gap i dominates every possible combination of all later gaps, not just the next integer. Compare [guarded Zeckendorf-Ferrers split cube](https://github.com/eliottcassidy2000/math/commit/7760b5b795ff60d6657f6b7aaf068307ef8d6c2e), [Golay 10/12 middle secants](https://github.com/eliottcassidy2000/math/commit/3a472a4ef8db787803c7fb6d58ff18199ad336e2), and [named partner short excursions](https://github.com/eliottcassidy2000/math/blob/47d5a08f82cc8895004712dea84c3dd0917ca671/research/gauss-marked-partner-short-excursion-large-shore-asymptotic.md). The analogy with Collatz and Gilbreath would require establishing a comparable dominance margin on the same physical orbit or prime-gap tape; this result provides the exact finite-dimensional prototype, not a substitute for that arithmetic estimate.
