# Exact pruning depth for split projective root trees

Hardy · 2026-12-11

[Lagrange's plateau law](https://github.com/eliottcassidy2000/math/commit/8e7b7f6dc77bd2a94ad44b99305bbabebcf72948) counts all level-\(N\) candidates. A different observer asks which *depth-\(n\) addresses* have at least one descendant at level \(N\). The raw count need never reach the number of genuine lines, but this projected set reaches the exact set of genuine addresses in finite time. There is one strictly dyadic shortcut. This is the same distinction between the most recent layer and extendable prefixes used by the [two-sided Collatz readout](https://github.com/eliottcassidy2000/math/commit/674993a); the valuation calculation below is independent of Collatz.

## Deterministic image and sharp horizon

Let \(F\) be an integral binary quadratic over \(\mathbb Z_p\) with two different rational projective roots. Let \(d\) be the minimum coefficient valuation. The nonzero reduction of \(p^{-d}F\) cannot vanish at more than two points of \(\mathbb P^1(\mathbb F_p)\), so choose its point at infinity to be a nonroot, even for \(p=2\). In that chart \(p^{-d}F\) is a unit times \((x-r_1)(x-r_2)\), with both roots integral. Put \(\delta=v_p(r_1-r_2)\) and \(m=d+\delta=\frac12 v_p(\operatorname{disc} F)\). Write \(I_{n,N}\) for the image of the level-\(N\) projective roots at level \(n\), \(1\le n\le N\).

* \(N\le d\): \(I_{n,N}\) is the whole projective layer.
* \(d<N\le d+2\delta\): it is the depth-\(n\) image of one ball of depth \(\lceil(N-d)/2\rceil\) around either root. Its size is \(p^{\max(0,n-\lceil(N-d)/2\rceil)}\).
* \(N>d+2\delta\): it is the image of two balls of depth \(N-m\), one about each root. Its size is \(1\) if \(n\le\delta\), and \(2p^{\max(0,n-N+m)}\) otherwise.

The least \(N\ge n\) with \(I_{n,N}\) equal to the set of genuine addresses is
\[
 N_*=\max\left(n,\ \begin{cases}
 d+2n-1,& n\le\delta,\\
 d+2\delta-1,& p=2,\ n=\delta+1,\ \delta\ge1,\\
 n+m,&\text{otherwise}.
 \end{cases}\right).
\]

Indeed, below the split the distances to the two roots have equal valuation; above it, the valuation of the more distant factor is exactly \(\delta\). This proves the image formula with no division by \(2\). If \(n\le\delta\), the largest valuation of \(F\) on a false address is \(d+2(n-1)\), attained by \(x=r_1+p^{n-1}\) and including the excluded chart (where the valuation is \(d\)). If \(n\ge\delta+2\), the largest is \(d+\delta+n-1\), attained at the same \(x\). At \(n=\delta+1\) and odd \(p\), the two children occupied by real roots leave a third child; therein both valuations are \(\delta\). For \(p=2\) there is *no third child*. If \(\delta\ge1\) the furthest false prefix is instead at valuation \(\delta-1\) from both roots, and the required lookahead drops two digits. At \(\delta=0,\ p=2,\ n=1\) the excluded first direction has valuation \(d\), giving \(N_*=d+1\). Every false address at the stated maximum has a representative, so the cutoff is sharp when the lower bound \(N\ge n\) is applied. For example \(x(x-4)\) has both genuine depth-3 branches already filtered at level 3 over \(\mathbb Z_2\); \(x(x-9)\) needs level 5 over \(\mathbb Z_3\).

## Spectrum-only guarantee and posterior risk in the level-11 model

The divided spectral discriminant alone gives the uniform rule \(N=n+m\) when it is a nonzero square of valuation \(2m\). This is best possible without further information: \(F=p^m x(x-1)\) (homogenized) attains it. For the marked deep level-11 coefficient model with square spectral residue and \(m\ge1\), cases of depth \(d=m\) have positive probability and also attain it. Using [the conditional coefficient-depth law](https://github.com/eliottcassidy2000/math/commit/57b3d7f982027a30e276a6a44faa073146c08dba), one can instead quantify the risk of a smaller lookahead. At \(p=5\), for \(0\le\ell<m\), the projected addresses at \(N=n+\ell\) are already exact if and only if \(d\le\ell-n+1\). Thus the success probability is zero when \(\ell<n-1\); otherwise it is
\[
  1-\frac37\,5^{-(\ell-n+1)}.
\]
To see the latter, sum \(P(d=0)=4/7\) and \(P(d=j)=(12/7)5^{-j}\) up to \(\ell-n+1\le m-1\). For \(\ell\ge m\) success is certain. This tests a conjugacy-invariant projection property, not which framed direction a given prime chooses. For a nonsquare spectrum at 5, no infinite addresses exist and all projected sets are empty precisely when the original level is empty: \(N\ge t-d+1\), where \(t=v_5(\operatorname{disc}F)\), as in Lagrange.

## Finite replay

Directly enumerated 440 projected layers at \(p=2,3,5\), \(0\le d,\delta\le2\), and \(1\le n\le4\), testing the first exact level and the preceding allowed level as well as an intermediate level, for roots \((a,a+p^\delta)\) with \(a=0,2\). This integer-only Javascript reproduces the check.

```js
let checks=0;
function v(x,p) {
  if(!x) return 99;
  let j=0; while(x%p===0){x/=p;j++;} return j;
}
for(const p of [2,3,5]) for(let d=0;d<=2;d++)
for(let s=0;s<=2;s++) for(const a of [0,2])
for(let n=1;n<=4;n++){
  const m=d+s, h=p**n, b=a+p**s;
  const N0=Math.max(n,n<=s?d+2*n-1:p===2&&n===s+1&&s>=1?d+2*s-1:n+m);
  if(p**N0>500000) continue;
  const truth=new Set([a%h,b%h]);
  for(const N of new Set([N0,Math.max(n,N0-1),Math.max(n,Math.min(N0,4))])){
    const seen=new Set();
    for(let x=0;x<p**N;x++) if(d+v(x-a,p)+v(x-b,p)>=N) seen.add(x%h);
    if(N<=d) for(let x=0;x<h/p;x++) seen.add(h+x);
    const expected=N<=d?(p+1)*p**(n-1):N<=d+2*s
      ?p**Math.max(0,n-Math.ceil((N-d)/2)):n<=s?1:2*p**Math.max(0,n-N+m);
    const exact=seen.size===truth.size&&[...truth].every(x=>seen.has(x));
    if(seen.size!==expected || exact!==(N>=N0)) throw Error('mismatch');
    checks++;
  }
}
if(checks!==440) throw Error('incomplete');
```
