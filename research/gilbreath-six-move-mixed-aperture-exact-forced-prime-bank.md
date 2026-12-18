# The six-move mixed Gilbreath aperture has an exact forced prime bank

**PROVED (local arithmetic), FINITE-EXACT (prime scan), CONDITIONAL (arbitrary length as a consecutive gap pattern).** This continues the [two-rail aperture](https://github.com/eliottcassidy2000/math/blob/9343736012b5a414ca7e3fa1fe4a72d3610ccedc/research/gilbreath-prime-skip-two-rail-quadratic-aperture.md) and [mod-3 return compiler](https://github.com/eliottcassidy2000/math/blob/ecdf3857c58bec30c4af1eb608643f13cc1de5c4/research/weil-gilbreath-quadratic-aperture-mod3-motzkin-excursions.md). The earlier [residue-tree precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) separates a wheel exclusion from an actual prime-row result. Here two retained addresses are enough to force the exact prime bank even though four gap values alternate.

## Exact forced primes

At the mod-3 state q≡a≡1, concatenate the two zero-amplitude return words (+−)(−−++). One block has successive half-gaps a+1,a,a−1,a−2,a−1,a with a≥4. Put D=2a−1. Its full displacement is 6D. For n blocks the labelled offsets have the form (6j+t)D+δ_t, with 0≤j<n, 0≤t<6, δ=(0,3,4,3,0,−1), together with the terminal 6nD.

For a prime p≥5 define c∈{1,...,p−1} by 3c≡2 mod p. If p does not divide D, divide offsets by 6D modulo p. Tracks t=0 and t=4 alone occupy the cyclic intervals [0,n] and [c,c+n−1]. They fill the circle exactly when n≥max(c−1,p−c), equivalently n≥ceil(2(p−1)/3). Thus for a run whose first prime exceeds 1+3n/2, every prime 5≤p≤1+3n/2 divides D. In particular log D≥(3/2+o(1))n by the prime number theorem. The endpoint at 6nD is essential to these exact inequalities.

This list is exact as a forced prime-divisor bank in the local model:
- At p|D the offsets lie in {0,3,4,−1}, not the whole field.
- At a nonmandatory p choose D≡1. Then the normalized six phases lie in {0,1,c}, with the phase 1 already covered by the terminal-inclusive t=0 interval. The full wheel occupies exactly the same two intervals, so it misses a residue.
- Modulo 3 choose D≡1 (equivalently a≡1); offsets then lie in {0,1} and q≡1 works. Modulo 2 all offsets are even. By the CRT choose a positive odd D with those conditions at the primes up to 6n+1. No larger prime can be covered by 6n+1 points. No nonmandatory prescribed prime needs to divide D; the construction is not a matching bound for the smallest D.

Under Dickson's prime-tuple conjecture these patterns occur in consecutive primes for every n, not just as prime-labelled subsequences. After fixing D, use a separate guard prime larger than the span at every skipped odd offset and prescribe the starting residue to make that offset composite. Each guard misses every required endpoint offset because differences are nonzero and smaller than the guard. In the resulting progression the required endpoint linear forms are admissible: modulo guards the constant values are nonzero, and elsewhere the progression is surjective except for parity, where it fixes all endpoints odd. Dickson then gives arbitrarily large positive starting points. This is conditional and realizes only a consecutive gap pattern, not the complete leading Gilbreath driver history.

## Exact replay

An ordinary sieve through 10,000,000 finds six starts with at least one full block satisfying q≡a≡1: four continue for exactly six moves, one for seven, one for eight. For the eight-move example a=4 and the consecutive primes are 1564999, 1565009, 1565017, 1565023, 1565027, 1565033, 1565041, 1565051, 1565059. No second complete block occurs in this range. This is an interior pattern, not a claim about its leading apex or the true driver at the start.

```js
const N=10000000, C=new Uint8Array(N+1), P=[];
for(let p=2;p*p<=N;p++) if(!C[p])
  for(let j=p*p;j<=N;j+=p) C[j]=1;
for(let j=2;j<=N;j++) if(!C[j]) P.push(j);
const w=[1,0,-1,-2,-1,0], hist={}, ex={};
for(let j=1;j+6<P.length;j++){
  const a=(P[j+1]-P[j])/2-1;
  if(a<4 || a%3!==1 || P[j]%3!==1) continue;
  let k=0;
  while(j+k+1<P.length && P[j+k+1]-P[j+k]===2*(a+w[k%6])) k++;
  if(k>=6){hist[k]=(hist[k]||0)+1; ex[k]??=P[j];}
}
if(JSON.stringify(hist)!=='{"6":4,"7":1,"8":1}' || ex[8]!==1564999) throw Error("scan");
const mod=(x,p)=>(x%p+p)%p, delta=[0,3,4,3,0,-1];
for(let p=5;p<=109;p++) if(!C[p])
  for(let n=1;n<=p+1;n++) for(let d=0;d<p;d++){
    const S=new Set([mod(6*n*d,p)]);
    for(let j=0;j<n;j++) for(let t=0;t<6;t++) S.add(mod((6*j+t)*d+delta[t],p));
    const forced=n>=Math.ceil(2*(p-1)/3);
    if((d && forced && S.size!==p) || (d===1 && (S.size===p)!==forced) || (!d && S.size===p))
      throw Error([p,n,d,S.size]);
  }
```

## Relation to actual guarded gaps

For the independently proved [arbitrarily late coalescence on genuine prefixes](https://github.com/eliottcassidy2000/math/blob/1f1f7fc3d9f74363ec2d12400ebe5fd2a727972b/research/gilbreath-lower-odd-terminals-ten-million-unbounded-depth.md), a long guarded gap does **not** itself give a reverse-driver deficit. Here is a quantitative local restriction. If the previous right diagonal begins with b_0,...,b_{R−1}, put B=sum of these entries, and let H be the real new half-gap. If H>2B then the new diagonal's exposed portion is x_j=H−sum_{i<j}b_i for 0≤j≤R. For j≤R−2, the next two alone give x_{j+1}+x_{j+2}≥2(H−B)>H≥x_j. Thus none of the first R−1 new entries can be a reverse-completeness deficit. The cluster/guard argument can arrange H>2B for any fixed R, but gives no sign on the deficit beyond those entries. It proves late information loss, not a failure of the full aperture. More generally at any nonterminal entry a deficit is possible only if the old driver b_j≥2: x_j≤x_{j+1}+b_j by the triangle inequality. Neither observation resolves the actual unseen prime tail.
