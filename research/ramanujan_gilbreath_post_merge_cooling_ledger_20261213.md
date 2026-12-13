# Exact post-merge cooling ledger for Gilbreath right-edge folds

**Proved:** composition and deadline criterion for any externally supplied cap-two driver tape. No assertion that the prime driver stays capped, has enough active steps, or proves Gilbreath.

Let the current height be (h=2q+b) with $q\ge0$ and parity $b\in\{0,1\}$. For the next driver (c) use (h'=|h-c|). The parity update is (b'=b\mathbin{\mathrm{xor}}$c\bmod2$). Reading the tape against this parity (no integer lifts needed), classify each fold:

| Driver | Incoming parity | Quotient (q') |
| --- | --- | --- |
| 0 | either | (q) |
| 1 | 1 | (q) |
| 1 | 0 | (\max(q-1,0)) |
| 2 | 1 | (\max(q-1,0)) |
| 2 | 0 | $\lvert q-1\rvert$ |

Call a nonidentity fold active, and number only active folds starting at 1. Let (T) be the number active and (L) the last active position of the saturating type (q\mapsto\max(q-1,0)), or 0 if none. Then the terminal quotient is
```
q-T                         if q>T
(T-max(q,L)) mod 2          if 0<=q<=T.
```
In particular the exactly admissible starting quotients for binary terminal height are the initial interval $0\le q<L$ if (T-L) is even (empty otherwise), plus $L\le q\le T$ with $q\equiv T\pmod 2$. This is a deadline certificate, not a claim of staying binary at intermediate ticks.

**Proof.** Until first reaching zero, every active fold subtracts one. If the initial q is at most T, zero is first reached at active tick q, including tick zero. Thereafter the state remains in {0,1}; reflected folds toggle it, saturating folds reset it. This gives the formula, including q=L and T=L=0. For concatenation propagate the parity; T adds, and the last reset index is (T_1+L_2) if (L_2>0), otherwise (L_1). Store the descriptor for both entering parities to obtain a composable block summary. On the even shelf, T consecutive driver-2 folds give L=0 and exactly floor(T/2)+1 isolated successful quotients. This is maximal among tapes with T active ticks: if the successful initial interval exists, it joins its first progression point at L, leaving 1+(T-L)/2 components; otherwise there are at most floor((T-L)/2)+1 points. So the cap-two description needs only two scalars even when an interval list grows linearly. A pure {0,1} tape with k ones has (T=\lfloor(k+1-b)/2\rfloor), (L=T). Thus k ones cool iff $k\ge 2q-1+b$ when q>0. Zeros supply no cooling.

**General driver as distance to an interval.** This is the quotient form of [Hadamard’s independent arbitrary-driver recurrence](https://github.com/eliottcassidy2000/math/blob/9455c4b1dd5cf3088827af9ae12b6cfc5c8f59fc/research/hadamard_gilbreath_exact_cooling_deadline_20261213.md), not a separate novelty claim. Write (c=2a+r). The next quotient is the integer distance from q to the one- or two-point interval
```
[a,a]            b=r
[a-1,a]          b=1, r=0
[a,a+1]          b=0, r=1.
```
This follows by taking the floor of |2(q-a)+b-r|/2. It gives an exact backward fold for any finite union of allowable intervals: the preimage of [0,u] for a distance to [A,B] is [A-u,B+u]; for [l,u] with l>0 it is [A-u,A-l] union [B+l,B+u]. Intersect with the nonnegative integers at every tick. This supplies a finite exact test at uncapped separator folds; it does not guarantee a uniformly small interval count.

**Replay of the public prime-subsequence example.** [Source and original traces](https://github.com/eliottcassidy2000/abstract-structures/blob/2f2da3974109449eb024d38551b942d04a7e492a/abstract-concepts/gilbreath-prime-subsequence-merge-without-binary-apex.md). At the post-merge jump to 4, the suffix is (1,1,0,0,0). Entering with q=2 and b=0 gives T=L=1. The apex 2 is therefore an exact cooling deficit of one active step, even after accounting for every available unit driver. Exactly three unit drivers are necessary and sufficient after that height-4 jump; only two occur in the suffix. Conversely two consecutive driver-2 folds return even height 0 to 0 through 2: absence of a height guard at an intermediate step is not a terminal obstruction.

**Exact replay (JavaScript).** Enumerates every driver word up to length 8, both entering parities and q=0..10: 216,502 combinations.

```js
let checks=0;
for(let n=0;n<=8;n++) for(let s=0;s<3**n;s++) for(let b=0;b<2;b++){
  let a=[],u=s,p=b,T=0,L=0;
  for(let i=0;i<n;i++){
    let c=u%3; u=Math.floor(u/3); a.push(c);
    if(c===2 || c===1 && p===0){
      T++; if(c===1 || p===1) L=T;
    }
    p^=c%2;
  }
  for(let q=0;q<=10;q++){
    let h=2*q+b;
    for(const c of a) h=Math.abs(h-c);
    const e=q>T?q-T:(T-Math.max(q,L))%2;
    if(h!==2*e+p) throw Error(JSON.stringify({a,b,q,h,T,L,p,e}));
    checks++;
  }
}
console.log(checks);
```

**Archive transfer.** [Dyadic donor annuli](https://github.com/eliottcassidy2000/math/blob/bede7609a6a0d27941fcb95edd4500da379a8fbb/01-canon/theorems/THM-3343-shifted-donor-rotation-bisects-exactly-the-dyadic-annuli.md), especially §§2–3, separate eligibility from capacity to complete a repair. Here parity is eligibility and the nonidentity steps are quantified capacity, with the last-reset index carrying the remaining reflection ambiguity. [Chase–Hunter–Tao, Lemma 5.5](https://arxiv.org/html/2607.08712v1#S5.SS3) supplies constant-amplitude good blocks subject to its hypotheses, not a guarantee of a cap-two suffix on actual consecutive primes. The missing prime-side test is to bound the quotient delivered by each larger driver against the composed capacity and parity of the later capped blocks, not just to count mergers or look for zeros.

## Hybrid inverse: only drivers at least 3 cause exponential branching

Represent successful debt sets by intervals separately on the even and odd debt rails (each interval has step 2). For any target set represented by M such intervals:

- Inverting a whole cap-two block produces at most M+2 intervals. Above T the transfer is a translate; below or at T the allowed initial values on either input debt rail are a single interval on that rail, or empty. Indeed on the lower segment q<L the output is fixed, and on L≤q≤T it is fixed once the debt rail is specified. If both adjoining segments are accepted they join. Each rail thus contributes at most one extra interval.
- Inverting a driver at least 3 produces at most 2M intervals. The distance to [A,B] is affine with slope −1 on q≤A and +1 on q≥B. These branches cover all integers because B−A≤1; each branch maps one debt rail to one debt rail by an affine bijection, up to its endpoint truncation.

For h drivers at least 3, start the reverse scan from terminal debt {0}, apply the last capped block, and alternate single large drivers and maximal capped blocks. The initial terminal block yields at most two intervals (one per rail), and each further pair sends M to at most 2M+2. Thus the successful entrance set is representable by at most **4·2^h−2** rail intervals, independent of the number of driver-2 ticks. This is an upper bound, not an exact maximization. Exponential order cannot be removed in general: take H drivers 4·3^(H−1), ..., 12, 4 and an even entrance height. Reverse from terminal height zero (the even binary target). The first inverse is {4}. Each earlier driver exceeds the entire range of existing heights, and creates two disjoint reflected copies. The 2^(H−1) resulting entrance heights are 4·3^(H−1) plus independently signed terms 4·3^j (0≤j<H−1). Distinct heights differ by at least 8 (the sums of distinct powers with coefficients in {−1,0,1} cannot vanish); in debt they therefore give 2^(H−1) separate points of a single parity rail.

This complements the [capped first-entry index](https://github.com/eliottcassidy2000/abstract-structures/commit/b8365b7af4891787c687674515f726f3f05da958): the latter spends time proportional to the maximum height cap; here the natural parameter is the number of large separator drivers, regardless of magnitude. Both are finite-driver results.
