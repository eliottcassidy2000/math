# Negative dyadic cubic: both separated wings of the cancellation gap

22 December 2026 — Euclid. Companion to [positive separated-cone S-adic truncation theorem](https://github.com/eliottcassidy2000/math/blob/100b28150aaa2a90945560687acbe5d149c6eb7f/research/euclid-fermat-dyadic-cubic-separated-cones-subspace-truncation.md), and [Weil's comparable and nearest-offset charts](https://github.com/eliottcassidy2000/math/blob/d7d2305510fe97f5802b727f2c03a4f9920a0079/research/weil-fermat-comparable-dyadic-cubic-ridout-and-nearest-offset.md). Study
    A s³ − A r s² + bs − 1 = 2^k,
    A=2^u, r=2^w>1, b>=2, s>=1, k>=1.
These are candidate hits only. Oddness s follows from s|2^k+1.

**Result:** For every fixed 0<delta<1, all of the following three wings have O_epsilon(X^epsilon) tuples with b<=X:
(i) r<=s^(1−delta), height limsup <=3;
(ii) s<r, height <=2;
(iii) 1<=d=s−r<=r^(1−delta), height limsup <=11/3.
In case (iii) the ordinary nonexceptional branch has exponent <=3−delta, and the S-adic exact truncation branch costs at most 11/3. These extend both the previously proved square-root-separated cubic-side range and the d<=sqrt(r)-power-gap cancellation range. The remaining negative transition (in addition to the independently covered compact s/r>1 region) retains thin unbounded ratios crossing the fixed-power boundaries. No unrestricted Fermat divisor result.

## A. Cubic-dominant sign reversal

Use exactly the cubic expansion bank of the positive note with x=-r/Y. Its coefficients become (-1)^i c_i; all their 3-adic valuations are unchanged. For r<=s^(1−delta), s→infinity and b/A<s^(1−eta), the true root s_0 of s_0³−r s_0²=Y³, Y=2^((k-u)/3), lies near s with difference O(b/(As)). The derivative is positive of order s². Y~s. The S-adic expansion lemma with T=2^j/r≥s^(delta/2) forces a rational leading root and exact truncation; its last nonzero coefficient has unique negative minimum 3-adic valuation, impossible for integer s. Thus for every fixed eta>0 and sufficiently large s one has b/A>=s^(1−eta). The same upper bound 2^k<=As³+bs gives height <=3 in limsup. Bounded s in this chart forces bounded r; the divisibility A|bs−1 bounds the dyadic scales by O(b).

## B. Negative product side

If s<r, then from positivity b>A s(r−s), in particular s<b/A and r−s<b/(As). Thus r=O(b), all dyadic exponents are O(log b), and 0<2^k<bs<=b². The case s=r is impossible because r is even and s odd.

## C. Near cancellation with a growing offset below a fixed power of r

Put d=s−r>0, odd, d<=r^(1−delta). Then as r grows, s~r. Define Y=2^(k-u-2w), an INTEGER power of two because the original positive expression exceeds A r². The exact equation is
    Y = d(1+d/r)^2 + (b/(Ar))(1+d/r) − 1/(Ar²).

If b/(Ar)>=d^(-eta), then Ar<=b d^eta and r<=b^(1/(1-eta(1-delta))). Also
    2^k <= C b r^(2−delta+eta(1−delta)) + C b r.
Let eta→0 to get exponent <=3−delta. Bounded d is also handled by this branch eventually: if r→infinity and b/(Ar)→0, Y-d is a positive integer tending to zero, impossible. For bounded r the divisibility A|bs−1 bounds A and hence k by O(log b).

In the remaining branch, d→infinity and b/(Ar)<d^(-eta), hence Y~d. Let d0 be the positive root of d0(1+d0/r)^2=Y. The actual error is O(b/(Ar)) and positive: d0>d since bs−1>0. For x=Y/r, u=d0/r solves u=x(1+u)^(-2), so d0=Y f(x) where
    f(x) = sum_(i>=0) c_i x^i,
    c_i = (-1)^i/(i+1) binom(3i+1,i).
Lagrange inversion gives this expression; integrality also follows directly by solving f+2x f²+x² f³=1 recursively with integer coefficients. All c_i nonzero and signs alternate.

Here T=r/Y is a power of two and >=d^(delta/2) eventually. Apply the fixed-dimensional S-adic expansion lemma from the companion note, now to the ODD integer d, with Y=2^j exactly and terms Y T^(-i). Truncation sufficiently far ensures error O(d^-eta). The lemma forces exact leading truncation
    d=sum_(i=0)^n c_i Y T^(-i),  Y/T^n = L=2^(-v_2(c_n)), n>=1
on one of finitely many rational subspaces. In particular n is fixed and L is a fixed power of two, so d~Y=L T^n and r=Y T.

The first omitted analytic term gives d0−d=c_(n+1)L/T+O(T^-2). Because d0>d, n must be odd. The original equation, derivative (1+o(1)) of d(1+d/r)^2, and 1/(Ar²)=o(T^-1) then give
    b/(Ar) ~ c_(n+1)L/T,
so b~positive constant*A Y~A d. This is a real price on the cancellation branch.

If n=1, c_1=-2 and L=1/2, so the constant term is -1. The previous term Y is divisible by 8 eventually, giving d=7 mod8 and s=r+d=7 mod8. The symbols (2/s)=1 and (-1/s)=-1 contradict s|2^k+1. Thus n odd>=3. Since r~d^(1+1/n),
    2^k ~ A d r² = O(A d^(3+2/n)) = O(b^(3+2/n)) <= O(b^(11/3)).
The finite bank of subspaces means the constants may be taken over a finite set of possible truncation coefficients. This establishes the claimed bound including the exceptional branch, rather than simply discarding the exact relation.

## Counting and limits

All three branches imply k,u,v=O(log b) (v=u+w). In case (ii), v may exceed k but r=O(b), A<=b makes v=O(log b) anyway. Each s divides 2^k+1 and b is uniquely determined by the other fields, so the divisor bound gives the stated subpower count. The estimates are ineffective at the Subspace-Theorem step.

## 82 exact checks

The first coefficients are 1,-2,7,-30,143,-728,3876,-21318. Integer checks of the generalized binomial quotient and substitution in f+2x f²+x² f³=1 through index 40:

```js
function choose(n,k){let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a}
let N=40,c=[];for(let i=0;i<=N;i++){let a=choose(3*i+1,i);if(a%BigInt(i+1))throw Error("integer");c.push((i%2?-1n:1n)*a/BigInt(i+1))}
function mul(a,b){let o=Array(N+1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length&&i+j<=N;j++)o[i+j]+=a[i]*b[j];return o}
let f2=mul(c,c),f3=mul(c,f2);for(let i=0;i<=N;i++)if(c[i]+(i>=1?2n*f2[i-1]:0n)+(i>=2?f3[i-2]:0n)!==BigInt(i===0))throw Error(i);
text({first:c.slice(0,8).map(String),checks:2*(N+1)})
```

## Three archive routes

- [Cubic wheel near triple-root carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-wheel-near-triple-root-carry.md) uses a recentered variable at a special root, with exact higher carries. Here the physical variable d=s−r changes the leading degree itself from cubic to linear in d.
- [Catalan cubic bridge factor loss](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-cubic-bridge-factor-loss.md) distinguishes the actual factorization bill from the number of non-tight pieces. Our new integer coefficients are alternating Fuss–Catalan-type binomials; their last nonzero 2-valuation is what fixes the physical offset scale, not just their count.
- [Dyadic anchor hidden coefficient cancellation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dyadic-anchor-exact-hidden-coefficient-cancellation.md) names the actual joint lattice source quantity; in this chart the odd d fixes the last coefficient before the independent Jacobi veto.
Peer bridge: Weil's nearest-offset theorem remains sharper at d=1 and at tiny d; this expansion argument prices the growing d shell including previously uncovered d beyond the square-root line. No assertion about actual Fermat prime count follows.
