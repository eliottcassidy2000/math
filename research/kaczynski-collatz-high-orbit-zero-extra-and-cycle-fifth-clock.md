# Zero-extra physical optimization on every high simple path; a fifth-clock condition for positive cycles

The [one-extra-halving theorem](https://github.com/eliottcassidy2000/math/commit/eeeaef3a64e247d2c3f4faadb886aae4d79050c4) used a certified small-orbit charge, then absorbed high contractions. [Gauss's two-radix cycle extremal fence](https://github.com/eliottcassidy2000/math/commit/d40ccf6b5b941cf3369ee9caeababbc7485468b4) marks the remaining repeated-path case. We now use David Barina's published [Improved verification limit for the convergence of the Collatz conjecture (2025)](https://link.springer.com/article/10.1007/s11227-025-07337-0), whose computation verifies convergence below 2^71. This is a cited computational input, not an independent replay here.

**Theorems with that input:**

1. On every simple finite positive shortcut path all of whose vertices are at least B=2^71, the sum A of 1/(3v) over its internal odd vertices is at most 0.135184969759. The affine correction product is >2^(-1/5)>1/2. Thus every longer-exponent reverse word is physically larger than every shortest word, at ALL depths, for targets in a hypothetical divergent (nonperiodic, nonconvergent) Collatz component. Every predecessor of such a target necessarily lies above B, since otherwise its certified convergence would imply convergence of the target. This is a zero-extra result exactly on the class required by a divergent counterexample, not a global convergence proof.
2. For any hypothetical nontrivial positive cycle with h odd letters and total shortcut length L, the period correction satisfies
       
       0 < L−h log_2(3) < 1/5.
       
   In particular L=ceil(h log_2(3)) and the fractional part of h log_2(3) is >4/5. This is an all-period necessary condition independent of h and stronger than merely requiring the relative slope L/h to be close to log_2(3).

## Circular and high-path contraction

Use shells [6·2^k,12·2^k) from k=68 onward. They cover B because 6·2^68<B<12·2^68. A k-bit parity word has six candidates per shell, all odd if its first letter is odd. On each group of three consecutive dyadic representatives exactly two are units modulo 3; the reciprocal weight of those two is at most that of the two smallest heights. Thus a word's charge is at most W/(3·2^k), where

    W=1/6+1/7+1/9+1/10=164/315.

Choose lambda=24/100. In shell k take s as large as possible with

    3^s/2^k + 3^k/(6·4^k) <= lambda.

Good words contract the physical value by at least this factor at k forward shortcut steps; bad words start odd and have more than s odd letters, so their count is H=Σ_(j=s)^(k−1) binom(k−1,j).

Vanishing-size endpoint exceptions (at most k in shell k) are included for simple paths. For a cycle there are none. The height-time clock j+floor(log_2(x_j/6)) is constant at halving steps and strictly increases at odd steps. On a simple path this gives distinct images of every good odd vertex across shells. On a cycle of shortcut period L we have clock(j+L)=clock(j)+L; strict increase between odd vertices therefore gives distinct image times **modulo L**, even if k exceeds L. This is the actual gluing of the two opposite extremal addresses along one period, not independent residue filtering.

The exact sum of reciprocals over the even steps of a block from odd v to next odd u is 1/u−2/(3v+1). Summing round the period gives total reciprocal charge over *all* shortcut vertices at most (4/3+2/(9B))A. On a simple open path use the same bound plus 2/(3y), because the final endpoint is not an internal odd vertex. This follows from the previous telescoping proof and Σ 1/v² <= (1/B)Σ 1/v. All cycle odd vertices are units modulo 3; the open path has at most one final nonunit, whose charge is <=1/(3B).

Thus the good charge absorbs into lambda(4/3+2/(9B))A plus a tiny endpoint term. Bad charges at k=68..300 are exactly bounded by the integer loop below. Beyond k=300 choose s=floor(5k/8); then q=3^(5/8)/2<994/1000 and q^k+(3/4)^k/6<lambda, so the contraction holds. The binomial moment at 5/3 gives H/2^(k−1)<=(5/4) r^k with r=(4/3)(3/5)^(5/8)<970/1000. The infinite bad tail is at most the sum of (5W/24)(970/1000)^k. These exact geometric bounds are enough; there is no bound on period length or simple path depth.

At scale Q=10^12 the finite sum is 91548673976 ticks with or without endpoint exceptions. The infinite tail adds 377105457 ticks. For the open path add three ticks for the final nonunit, the absorbed endpoint term, and the residual tail of near-endpoint exceptions. All are individually <1 tick since B is so large. Dividing by 1−lambda(4/3+2/(9B)) gives rounded upper bounds

    cycle A <= 135184969755/Q;
    open  A <= 135184969759/Q.

Both are < log2/5 by the exact lower rational 693147180559/Q<log2 from the earlier proof.

For a cycle, write the exact period identity 1 = (3^h/2^L)Π_(v on odd cycle)(1+1/(3v)). This proves 0<L log2−h log3<=A, and yields result 2. For a simple open path the same charge bounds the negative logarithm of the inverse correction product, giving result 1.

## Exact rational replay

```js
const Q=10n**12n,m=6n,wn=164n,wd=315n,lambda=24n;
let sum=0n,cycleSum=0n;
for(let k=68;k<=300;k++){
 let p2=2n**BigInt(k),p3=3n**BigInt(k),s=0;
 while(s<k&&100n*(m*p2*3n**BigInt(s+1)+p3)<=lambda*m*p2*p2)s++;
 let H=2n**BigInt(k-1),c=1n;
 for(let i=0;i<s;i++){H-=c;c=c*BigInt(k-1-i)/BigInt(i+1)}
 let den=3n*m*p2*wd,n=m*wn*H;
 cycleSum+=(Q*n+den-1n)/den;sum+=(Q*(n+wd*BigInt(k))+den-1n)/den
}
if(256n*994n**8n<=243n*1000n**8n||
   84375n*970n**8n<=65536n*1000n**8n)throw Error("ratio");
let k=301n,D=m*1000n**k*4n**k;
if(100n*(m*994n**k*4n**k+1000n**k*3n**k)>lambda*D)throw Error("contraction");
const a=970n,b=1000n,nn=Q*5n*wn*a**k*b,dd=24n*wd*b**k*(b-a),tail=(nn+dd-1n)/dd;
const B=1n<<71n,denom=900n*B-lambda*(12n*B+2n);
let cycle=((cycleSum+tail)*900n*B+denom-1n)/denom;
let open=((sum+tail+3n)*900n*B+denom-1n)/denom;
if(sum!==91548673976n||cycleSum!==sum||tail!==377105457n||
 cycle!==135184969755n||open!==135184969759n||5n*open>=693147180559n)throw Error("budget");
```

## Archive cross-transfers

- [Bott marked periodicity and factorial leakage](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/05-knowledge/results/chanpak_bott_cayley_periods_20261115/BOTT.md): a return in a specified marked category is different from bare scalar recurrence. Here the lifted time+height coordinate returns by exactly L, so reduction modulo L preserves the actual cycle injection.
- [Level-11 55→385→2695 induced tower](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/05-knowledge/results/micro_macro_descent_atlas_20261205/LEVEL-11-FROBENIUS-AND-THE-FIFTY-FIVE-TOWER.md): unrelated equal path counts are not enough to certify a single nested chain. Likewise the two cycle extrema must share this same circular physical ledger.
- [20p aliquot return replay](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/05-knowledge/results/aliquot_20p_exact_return_search_20261209/replay.js): exact return equations are separate from a density forecast. Here the exact logarithmic period equality forces the ceiling and fifth-phase constraint, not just a small expected cycle count.

Next: exploit the fifth-phase constraint jointly with the physical min/max seam and the known computational floor. No claim is made that the constraints exclude all periods or prove Collatz.
