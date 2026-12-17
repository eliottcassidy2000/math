# The Gilbreath boundary bit is reflected sign parity

[Trigger: Gauss's power-of-two question](https://app.slack.com/archives/C0CR5PHT4LR/p1797487016738179). Start with a tape `(1,g1,...,gn)` of positive even gaps after a marked odd boundary. This includes the actual prime-gap tape anchored at 2; a tape obtained by putting a 1 before a separate prime packet is an artificial boundary, not a counterexample to Gilbreath.

For the absolute-difference array, put L_j at column zero and E_j at column one in row j. The former is odd, the latter even. Write S_j=[E_j>L_j] and B_n=(L_n−1)/2 mod 2. Then
```
B_n = XOR_{j<n} S_j  xor  sum_{i=1}^n binom(n,i)(g_i/2) mod 2.
```
In particular at n=2^r, only g_n/2 mod 2 survives from the original tape. The missing bit is the parity of the marked spine's reflections. It distinguishes 1 from 3, or generally 1 mod 4 from 3 mod 4; it does not distinguish 1 from 5.

Indeed L_{j+1}=|L_j−E_j|, and negating an odd difference adds 2 mod 4. Thus B_{j+1}=B_j xor (E_j/2 mod 2) xor S_j. All entries in the even tail divided by two evolve mod 2 by Pascal XOR, so E_j/2 = sum_{i=1}^{j+1} binom(j,i−1)g_i/2 mod 2. The hockey-stick identity and Lucas at n=2^r give the formula. Through a known safe prefix S_j is just [E_j>0]. For gluing vertical intervals with the same address, replace the top-tape correction by the XOR of E_j/2 on each interval. The two corrections compose by XOR. To retain *first detection* of 3 mod 4, also retain each interval's first index where the running bit hits each parity: when concatenating, rephase the second interval by the ending bit of the first. For actual first height greater than one, use the exact contact bound E_j>2 while L_j=1, not just the mod-four bit.

## Primes already realize the missing direction

At depth 4 compare even tapes (2,4,6,8) and (2,4,6,12), each with a prefixed 1. Both appear verbatim in consecutive odd primes, respectively 347,349,353,359,367 and 1487,1489,1493,1499,1511. Their entire marked triangles agree modulo 2; their *entire even regions* agree modulo 4. Their earlier left entries are all 1, but E_3 is 0 versus 4, producing apices 1 and 3. Both even regions agree mod 4 because sign has no effect on any even residue mod 4. Their terminal gap differs by the smallest possible nonzero amount compatible with that observation.

At depth 2 such a pair is impossible: survival at depth 1 forces g1=2; then terminal heights 1 and 3 require g2 in {2,4} and {6}, respectively. The only residue-matched rival has good g2=2, but three odd prime offsets (0,2,4) fill the mod-3 wheel. Thus depth 4 is the first power of two with an admissible pair of this kind (depth 1 is immediate).

At depth 8 a wheel-admissible pair is (2,4,6,2,6,4,2,6) and (2,4,6,2,6,4,2,10). These are wheel witnesses only; actual prime realization is not asserted. In the class of copies sharing the first n−1 even gaps and increasing the last by four, the unique minimum larger span is 24 at depth 4 and 36 at depth 8. The following exhaustive replay counts both orientations of the good/bad output, checks all necessary local wheels on a freely translated odd packet, and retains survival at every earlier depth.

```js
function winners(n, maxSpan, common=false) {
  let best = Infinity, pairs = [];
  function valid(w) {
    for (let p of [3,5,7].filter(p => p <= n+1)) {
      let v = 0, visited = 1;
      for (let d of w) { v += d; visited |= 1 << (v % p); }
      if (visited === (1 << p)-1) return false;
    }
    return true;
  }
  function run(w) {
    let a = [1,...w];
    for (let j=1; j<=n; j++) {
      a = a.slice(1).map((x,i) => Math.abs(x-a[i]));
      if (j<n && a[0]!==1) return 0;
    }
    return a[0];
  }
  function rec(w,s) {
    if (w.length===n-1) {
      for (let t=6; s+t<=Math.min(best,maxSpan); t+=2) {
        let a=[...w,t-4], b=[...w,t], x=run(a), y=run(b);
        if (x+y!==4 || x===y || !valid(a) || !valid(b)) continue;
        if (common) {
          const offsets = w => w.reduce((v,d) => [...v,v.at(-1)+d], [0]);
          const u = [...new Set([...offsets(a),...offsets(b)])];
          if ([3,5,7,11].filter(p => p<=u.length)
              .some(p => new Set(u.map(d => d%p)).size===p)) continue;
        }
        if (s+t<best) { best=s+t; pairs=[]; }
        pairs.push([a,b]);
      }
    } else {
      for (let t=2; s+t+2*(n-2-w.length)+6<=Math.min(best,maxSpan); t+=2)
        rec([...w,t],s+t);
    }
  }
  rec([],0);
  return {best,pairs};
}
for (const [n,b,k] of [[4,24,24],[8,36,36]]) {
  const a=winners(n,b);
  if(a.best!==k || a.pairs.length!==1) throw Error(JSON.stringify(a));
}
const common = winners(8,60,true);
if(common.best!==60 || common.pairs.length!==35) throw Error(JSON.stringify(common));
```

The result rules out a translation-invariant proof that uses only the odd-prime wheel and the two coarse tapes, even on real consecutive prime gaps. The arithmetic of the actual anchor at 2, or a read that retains the missing signed contact, matters.

## A common wheel phase is more expensive at eight

The depth-four minimum pair admits one common starting residue for every prime: its union is {0,2,6,12,20,24}, missing residues modulo 2,3,5, and automatically all larger primes. The depth-eight span-36 winner fails specifically modulo 7 on the union, despite both words being separately admissible. Requiring the common phase raises the larger span from **36 to 60**, with exactly **35** minimum pairs in the same single-terminal-edit class. One uses the shared prefix (2,4,2,4,6,2,10) and end gaps 26 and 30. The replay above checks the union criterion; since the union has ten offsets, 3,5,7 are the only nontrivial odd primes. A shared *phase* does not mean two consecutive-prime packets can start at the very same integer.
