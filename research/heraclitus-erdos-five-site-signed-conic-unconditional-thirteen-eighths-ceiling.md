# The signed conic's exact local leading ledger and a sharp 13/8 carrier ceiling

2026-12-22. Extends [Shannon's new primitive 13/8 construction](https://github.com/eliottcassidy2000/math/blob/3150b91720b87d8153e1ddb1edf322bc0ad07ccb/research/shannon-erdos-five-site-conic-four-phase-primitive-thirteen-eighths.md). This is a matching **unconditional** leading upper bound for that fixed conic carrier, including noncomparable coordinates, both parity classes and arbitrary common scalar. It does not cap other nonlinear or nonconic five-site families.

## Definitions and theorem

For primitive integers A,B let
    F=(A²-2AB-B², B²-2AB-A², A²+B²,-A²+4AB-B²),
and assume all four F_i nonzero with pairwise distinct squares. Put c=gcd(F_i), b_i=(F_i/c)², P=prod_i b_i, and consider five sites 0,gP/b_i for arbitrary positive integer g. These are exactly the primitive normalization of the earlier reciprocal carrier times any scalar. Let T=max(|A|,|B|), q=AB(A-B), r=A+B. All q,r are nonzero for distinct squares.

For a prime p and five sites, define E_p as the maximum untruncated path exponent sum_k max(m_k/2-1,0), where m_k are the counts of roots congruent to the path center modulo p^k. Equivalently, at each named root list the valuations w1>=w2>=w3>=w4 of its four incident differences: twice its path exponent is w2+w3+w4, and E_p is the maximum over roots. That formula follows by summing rewards of the consecutive 5-,4-,3-,2-leaf intervals. Scalar g adds exactly (3/2)v_p(g) to E_p.

**Full valuation ledger.** For every odd prime p before scalar g,
    E_p = v_p(P) + v_p(q) + (1/2)v_p(r).
The dyadic formula is below; its difference from that expression is at most 2.

**Carrier theorem.** Uniformly in all valid A,B,g with height <=X,
    A_5 <= X^(13/8+o(1)).
Shannon's lower construction reaches X^(13/8)/(log X)^(3+o(1)) within this same carrier, so 13/8 is its exact leading exponent. In particular additional powers on a scalar trunk, or taking parameter ratios near one of the four coordinate zeros, cannot improve the exponent.

## Six literal signed differences

With D_ij=F_i²-F_j², direct multiplication gives

    D12 = -8 q r
    D13 = -4 q r
    D23 =  4 q r
    D14 =  4 q (A-3B)
    D24 =  4 q (3A-B)
    D34 =  8 q (A-B).

Thus the supposedly extra conic phases A-3B and 3A-B are exactly pair-only; the A-B phase also has one deeper pair 34, not a hidden third branch. At odd p, the factors A,B,A-B,A+B are pairwise coprime in the prime-wise sense (gcd divides 2), and the three residual factors r,A-3B,3A-B cannot share an odd prime (their pairwise relations eliminate to 4B or 8B).

As in Shannon, the six gcd tests on F_i show no odd prime divides two distinct F_i: the pairwise sums or differences are linear products in A,B, and the sole additional possibility B=3A in the F4,F2 pair gives F2=2A². If both parameters odd then every F_i is 2 mod4 up to sign, so c=2; otherwise c=1. Consequently the b_i are pairwise coprime, and gcd(P/b_i)=1. At an odd p dividing b_i, the ordinary four-root face is formed by zero and the three other reciprocal sites, of depth v_p(b_i). The outsider is a unit. Such a p cannot also divide q. The only extra triple possible inside that face is r=A+B at p=3 with i=4; the factor table identifies its additional depth exactly v_p(r). Other extra depths are pairs and earn zero. If p does not divide P, zero is an outsider, the four nonzero sites share depth v_p(q), and only the branch r gives an extra triple of depth v_p(r); individual deeper pairs again earn zero. This proves the full odd-prime formula, including the p=3 nested exception rather than overcounting it.

## Complete dyadic classification

Let u=v_2(q), v=v_2(r). Before scalar:
- Opposite parity A,B: all b_i odd, the quartet depth is u+2; residual split is two pairs. E_2=u+2.
- Both odd: divide each F_i by 2; all resulting b_i odd. If v=1 then E_2=u+1. If v=2 then E_2=u+5/2 (the deeper triple is 124, not 123). If v>=3 then E_2=u+v/2+1 (the deeper triple is 123).

Proof: in the normalized opposite-parity differences, all residual linear factors except q are odd; the four cross-pair valuations equal u+2 and the two within-pair valuations equal u+3. For both odd, the six residual edge valuations after removing u are
    (12,13,23,14,24,34) = (v+1,v,v,v_2(A-3B),v_2(3A-B),1+v_2(A-B)).
Exactly one of v_2(A-B),v is one. If v=1 the 14 and 24 residuals equal one and there are two deeper pairs. If v=2 the 14 and 24 residuals are at least three, and the 124 triple has residual depth exactly three (edge12). If v>=3 the two residuals are exactly two and the triple123 has residual depth v. The untruncated path counts give the displayed values. All dyadic corrections to the odd-prime expression are bounded by 2, which is all the global theorem needs.

## Aspect-ratio and scalar-proof ceiling

The integral height before scalar is max_i P/b_i, the product of the three largest b_i. On the compact real projective line, no two F_i have a common zero (the same pair checks over characteristic zero suffice); hence at most one |F_i| can be below c0 T² for an absolute c0>0. The other three have magnitude Theta(T²) uniformly. This gives
    max_i P/b_i = Theta(T^12)
even when one coordinate tends close to a zero and regardless of parity. The gcd reduction is bounded, no arbitrarily large content is hidden.

An untruncated local shell with maximal root depth k has measure <=5 p^-k; for k beyond the largest pair valuation K only one root can continue, costing p^(-1/2) per layer. Hence J_p <= (1+5K+5/(sqrt p-1)) p^E_p, which also upper-bounds the actual weight with valuations 0,1 capped at one. At primes not dividing the difference product the normalized factor <=1 by disjointness; over its prime divisors the factor product is X^o(1) by the divisor bound. Thus the exact ledger yields
    log A_5 <= (3/2)log g + log P + log|q| +(1/2)log|r| + o(log X)
             <= (3/2)log g + (39/2)log T + o(log X).
As log height = log g+12log T+O(1), this is <=(13/8)log X+o(log X). Notice that the common-trunk price is lower in gain per height than the conic's 13/8, so arbitrary activation cannot beat the ceiling even if it recovers every simple-prime loss. Noncomparable parameters are checked by compactness, not assumed generic.

## Three fresh archival mechanisms

- [The conic square hides the Paley arrow](https://github.com/eliottcassidy2000/math/blob/29475627a1b7d7dc89d7998fba8040d99e632f92/05-knowledge/results/chanpak_moonshine_prime_blocks_20261118/CONIC_SIGN_LOSS_AND_TARGET_LIFT.md): the signed coordinate difference and sum must be retained before squaring. Here D_ij factors distinguish the literal triple from a deeper isolated pair.
- [August LRC four-axis inverse-branch/root-difference probe](https://github.com/eliottcassidy2000/math/blob/80d7fed8e72b55466775a8ec1bbe15420a0e390e/04-computation/lrc_r5_owner_node_inverse_branch_root_difference_four_way_probe_20260816.py): retain the two named branch and difference registers before summing. Here ordinary face h and r-triple depth are kept separately; the nested p=3 contribution adds, rather than being discarded or counted as two independent Haar balls.
- [CM ideal exact dyadic content rule](https://github.com/eliottcassidy2000/math/blob/a8fbb25bac8f9bea27653dfbacb249ccc1f04cdc/05-knowledge/results/riemann_cm_ideal_norm_content_exact_dyadic_rule_20261211.md): prime 2 must be read after actual normalization, not by transplanting the odd-prime law. Here content c=2 changes the deeper triple from 123 to 124 in the v=2 case. No CM ideal theorem is implied.

## Exact replay
6,180 primitive signed parameter configurations and 76,048 prime-ledger checks including both parity classes, all four dyadic correction types, and all six named pair difference constraints implicitly through direct valuations. Run as JavaScript function body.
```js
const abs=n=>n<0n?-n:n;function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}function vp(a,p){a=abs(a);if(!a)throw Error("zero");let h=0;while(a%p===0n){a/=p;h++}return h}function primes(n){n=Number(abs(n));let s=[];for(let p=2;p*p<=n;p++)if(n%p===0){s.push(p);while(n%p===0)n/=p}if(n>1)s.push(n);return s}let cases=0,checks=0,dyadic=new Map();for(let A0=-50;A0<=50;A0++)for(let B0=-50;B0<=50;B0++){let A=BigInt(A0),B=BigInt(B0);if(gcd(A,B)!==1n||!A||!B||A===B||A===-B)continue;let F=[A*A-2n*A*B-B*B,B*B-2n*A*B-A*A,A*A+B*B,-A*A+4n*A*B-B*B];if(F.some(x=>!x)||new Set(F.map(x=>String(x*x))).size!==4)continue;let c=F.reduce((g,x)=>gcd(g,x),0n);if(c!==1n&&c!==2n)throw Error("content");let b=F.map(x=>(x/c)**2n);for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)if(gcd(b[i],b[j])!==1n)throw Error("pair gcd");let P=b.reduce((x,y)=>x*y,1n),q=A*B*(A-B),r=A+B,xs=[0n,...b.map(x=>P/x)],ps=new Set([2,...F.flatMap(primes),...primes(A),...primes(B),...primes(A-B),...primes(A+B),...primes(A-3n*B),...primes(3n*A-B)]);for(let p0 of ps){let p=BigInt(p0),E2=0;for(let i=0;i<5;i++){let vv=xs.filter((_,j)=>j!==i).map(x=>vp(x-xs[i],p)).sort((a,b)=>b-a);E2=Math.max(E2,vv[1]+vv[2]+vv[3])}let base=2*vp(P,p)+2*vp(q,p)+vp(r,p);if(p>2n&&E2!==base)throw Error([A0,B0,p0,E2,base]);if(p===2n){let u=vp(q,p),v=vp(r,p),want=c===1n?2*u+4:v===1?2*u+2:v===2?2*u+5:2*u+v+2;if(E2!==want)throw Error(["dyadic",A0,B0,u,v,E2,want]);dyadic.set(E2-base,(dyadic.get(E2-base)??0)+1)}checks++}cases++}return {cases,checks,dyadic:[...dyadic]}
```
