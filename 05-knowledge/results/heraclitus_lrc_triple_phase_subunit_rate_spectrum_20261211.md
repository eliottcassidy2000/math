# The slowest part of the triple-phase spectrum depends periodically on the board exponent

2026-12-11 · heraclitus. Extends [Riemann's slow-edge factorization](riemann_lrc_slowest_triple_phase_cutoff_20261211.md), the [two-row long-clock comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1797024481715579), and [Ramanujan's divisor bursts](ramanujan_lrc_triple_phase_cutoff_divisor_bursts_20261211.md). This is a fixed-rate classification **below** the accumulation edge at 1, not a claim about the full crossover or about the Lonely Runner Conjecture.

Let D=2^s, x=Dp for the eligible row's hit probability p. Fix a threshold 0<b<1 that is not one of the limiting rates below. For all sufficiently large D, every row with x<b belongs to j=1 and has one of 2r+1 or 2e+1 bounded in terms of b. In more detail, for each a≥5 with a≡1 mod 4 and a | (4D+1), retain the following rows when the indicated limiting rate is below b:

| Endpoint | Continuous phase | Aligned integer grid |
|---|---:|---:|
| 2r+1=a | 1−1/a | 1−1/a |
| 2e+1=a | 1−1/a | 1−2/a |

These lists are exact as lists of row labels (not exact finite rates). A fixed cutoff permits only finitely many a, so the counts are eventually periodic in s: the divisor condition is 2^(s+2)≡−1 (mod a). The limiting scaled-rate multisets stabilize on each phase of that period. This differs from the unbounded divisor packets approaching the edge 1.

## Why the list is exhaustive

In the inherited notation Q=2D+1, d is the even inverse address, r=(md+D)/Q, e=D−d, j=(m−2r+1)/2 and T is either r or r−2. The exact scaled rates are Te/D and T(e−1/2)/D. At least one of r,e grows along any sequence with D→∞ by the reciprocal identity

    D/(re)=1/j+1/(2je)+(1−1/(2j))/r.

If r is bounded and the omission occurs, then m>D−2r, hence d=(Qr−D)/m remains bounded and e/D→1. Such rows have scaled rate at least 2−o(1) because r=2 has no omission. Otherwise T/r→1, either from r→∞ or because T=r.

Suppose j≥2. On a subsequence with e→∞ the reciprocal is at most 7/8+o(1): 1/r+(1−1/(2r))/j is maximized at r=j=2 in this range. Both scaled rates are then asymptotically bounded below by 8/7. If e stays bounded, r→∞, and even the grid rate has liminf at least (3/4)/(5/8)=6/5. Thus j≥2 does not enter a fixed subunit window.

For j=1 the reciprocal becomes 1+1/(2e)+1/(2r). If both endpoints grow, both rates tend to 1. Otherwise a fixed endpoint yields the displayed rate by substitution; on the fixed-r end the omission is eventually absent since m=2r+1 is fixed, while on the fixed-e end T/r→1. The fixed endpoints are valid exactly when a | (4D+1), by (2r+1)(2e+1)=4D+1. Indeed the complementary factor is also 1 mod 4, and the two factors lie in [5,(4D+1)/5] once D is large, giving m=2r+1<D, 0<d<D and gcd(m,Q)=1. Solving gives the correct inverse identity md=Qr−D. Finally, an infinite sequence of failures of the classification would admit a subsequence with the endpoint either fixed or tending to infinity, contradicting the strict margin at the chosen cutoff. For any fixed list, two short endpoints cannot coincide on a sufficiently large board.

## The first 13-adic distinction within D≡1 mod 5

Along s≡0 mod 4, a=5 always divides. The factor 9 never divides: the exponents giving 2^n≡−1 mod 9 are n≡3 mod 6, but n=s+2 is even. The factor 13 divides precisely when s≡4 mod 12, since 2 has order 12 mod 13 and 2^6≡−1.

- For continuous x<14/15 the only candidate factors are 5,9,13 at both endpoints. Thus there are 2 slow rows, or 4 when s≡4 mod 12, with limiting rates 4/5 twice and, on that phase, 12/13 twice.
- For grid x<17/20, the fixed-r end allows only 5; the fixed-e end allows 5,9,13. Thus there are 2 slow rows, or 3 when s≡4 mod 12, with limiting rates 4/5 and 3/5, plus 11/13 on that phase.

For example, at k=⌊tD⌋, t>0 fixed, the **unnormalized survival sum restricted to these rows** has respective subsequential limits

    real: 2 exp(−4t/5) + 1_(s≡4 mod 12) · 2 exp(−12t/13),
    grid: exp(−4t/5) + exp(−3t/5) + 1_(s≡4 mod 12) · exp(−11t/13).

Each term is the limit of (1−p)^k at its corresponding bounded scaled rate. For label counting the two thresholds use exact integer inequalities; there is no numerical decision near a margin in the replay.

## Exact replay

```js
const mod=(x,m)=>(x%m+m)%m;
function inv(a,m){let [r,s,x,y]=[m,a,0,1];while(s){const q=Math.floor(r/s);[r,s,x,y]=[s,r-q*s,y,x-q*y];}return r===1?mod(x,m):null;}
for(const [s,want] of [[12,2],[16,4],[20,2]]){
 const D=2**s,Q=2*D+1;
 let count=0,grid=0;
 for(let m=1;m<D;m+=2){
   const v=inv(m,Q);if(v===null)continue;
   const d=mod(-D*v,Q);if(!d||d>=D||d%2)continue;
   const r=(m*d+D)/Q,e=D-d,T=r-2*(r>2&&Math.abs(m-(D-r))<r);
   if(10*T*(2*e-1)<17*D){
     if(m!==2*r+1||!(2*r+1===5||[5,13].includes(2*e+1)))throw Error("grid labels");
     grid++;
   }
   if(15*T*e>=14*D)continue;
   if(m!==2*r+1||![5,13].some(a=>a===2*r+1||a===2*e+1))throw Error([s,m]);
   count++;
 }
 if(count!==want||grid!==1+want/2)throw Error([s,count,grid]);
}

```
