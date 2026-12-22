# A complete distinct-prime cover with a genuine induced pentagon

22 December 2026. Completes [Hadamard's actual five-prime partial bank and two-axis comparability theorem](https://github.com/eliottcassidy2000/math/blob/e8294eec9005c439c8db2b4188b3c5133773b07f/research/hadamard-eight-guard-cover-and-two-axis-perfect-graph.md): the induced C5 can survive inside an actual, complete, irredundant cover by distinct prime doubling periods. This is not a minimal-guard result, nor an advance on the global minimal Sierpiński/Riesel numbers.

**Theorem.** There is a 21-guard irredundant distinct-prime covering system of period 360 whose overlap graph contains an induced C5 on the first five named guards. Every order is 2,3,5-smooth. The complete system has 169 phases with one witness, 172 with two, and 19 with three, none higher.

A guard (p,d,r) means p is prime, ord_p(2)=d, and the covered exponents are n≡r mod d. The last column is a named private exponent (mod 360), not just a count.

p | d | r | private exponent
---|---|---|---
5 | 4 | 0 | 4
151 | 15 | 10 | 55
13 | 12 | 1 | 13
41 | 20 | 1 | 41
7 | 3 | 0 | 3
31 | 5 | 2 | 7
17 | 8 | 2 | 34
73 | 9 | 2 | 65
11 | 10 | 9 | 19
19 | 18 | 17 | 35
241 | 24 | 22 | 46
331 | 30 | 1 | 31
37 | 36 | 26 | 134
61681 | 40 | 38 | 158
631 | 45 | 5 | 5
61 | 60 | 43 | 43
433 | 72 | 23 | 311
18837001 | 90 | 23 | 113
4562284561 | 120 | 11 | 131
181 | 180 | 14 | 14
168692292721 | 360 | 86 | 86

All 21 order values are distinct, so none of the guard names can coincide. The first five guards are exactly Hadamard's partial C5, with the five original private exponents chosen as 4,55,13,41,3. Thus all five remain essential after completing the cover. Pairwise overlap of any congruence classes is the exact CRT test r_i≡r_j mod gcd(d_i,d_j). For the first five guards it gives edges (1,2),(2,3),(3,4),(4,5),(5,1), and no other edges. Since overlap is independent of other guards, the induced cycle is preserved. It is a literal odd-hole obstruction to perfection of the overlap graph of an actual complete cover. The complete graph itself has triangles, so we do **not** assert that its maximum witness multiplicity is two.

The cover was found by avoiding the five named private residues in each admissible class, then searching the divisors of 360. Each proposed order had at least one primitive prime divisor; afterwards all names were resolved explicitly. In particular Φ_90(2)=18837001 and Φ_120(2)=4562284561 are prime, and Φ_360(2) has the prime factor 168692292721 (cofactor 469775495062434961). The table's primality and exact doubling order are independently checkable by trial division and modular exponentiation (largest square-root trial limit <411,000).

## Actual Sierpiński and Riesel coefficients

Using one common CRT lift, choose k_plus≡−2^(−r) mod p and k_minus≡+2^(−r) mod p at every guard, with odd parity. The least positive odd lifts for this **particular** guard system are:
* plus: 328998232387604931256313163190616406487058781829353511494533939
* minus: 31659428131224514773904696292594304600523912556356577153855451
* product of guard primes: 180328830259414723015108929741605355543791347192855044324194695

Both coefficients exceed every guard prime. Consequently for every n≥0 the corresponding number k_plus·2^n+1 or k_minus·2^n−1 has a proper prime divisor. This is an explicit complete arithmetic cover containing the original induced pentagon, not merely a congruence-cover completion with unnamed singleton holes.

A randomized search holding this period and the 16 added distinct orders fixed did not find a solution with no triple witnesses; that is not an impossibility proof. The next meaningful problem is to construct a two-hit completion (or prove none can retain the original five guards). Since each pair of congruence classes is compatible exactly by CRT and a clique of pairwise-compatible classes has a common phase, clique number equals maximum witness multiplicity. A two-hit complete extension with induced C5 would therefore require at least three disjoint-read layers even though its witness multiplicity is two.

## Exact replay

```js
const P=[{"d":4,"r":0,"p":5},{"d":15,"r":10,"p":151},{"d":12,"r":1,"p":13},{"d":20,"r":1,"p":41},{"d":3,"r":0,"p":7},{"d":5,"r":2,"p":31},{"d":8,"r":2,"p":17},{"d":9,"r":2,"p":73},{"d":10,"r":9,"p":11},{"d":18,"r":17,"p":19},{"d":24,"r":22,"p":241},{"d":30,"r":1,"p":331},{"d":36,"r":26,"p":37},{"d":40,"r":38,"p":61681},{"d":45,"r":5,"p":631},{"d":60,"r":43,"p":61},{"d":72,"r":23,"p":433},{"d":90,"r":23,"p":18837001},{"d":120,"r":11,"p":4562284561},{"d":180,"r":14,"p":181},{"d":360,"r":86,"p":168692292721}];
const expected=[4,55,13,41,3,7,34,65,19,35,46,31,134,158,5,43,311,113,131,14,86];
const L=360;
function pow(a,b,p){let x=1n,y=BigInt(a),m=BigInt(p);for(let e=BigInt(b);e;e>>=1n){if(e&1n)x=x*y%m;y=y*y%m}return x}
function prime(p){if(p<2)return false;if(p%2===0)return p===2;for(let i=3;i*i<=p;i+=2)if(p%i===0)return false;return true}
function fac(d){let f=[];for(let i=2;i*i<=d;i++)if(d%i===0){f.push(i);while(d%i===0)d/=i}if(d>1)f.push(d);return f}
for(let z of P)if(!prime(z.p)||pow(2,z.d,z.p)!==1n||fac(z.d).some(q=>pow(2,z.d/q,z.p)===1n))throw Error("prime/order")
if(new Set(P.map(z=>z.p)).size!==P.length)throw Error("duplicate")
const hist={};for(let x=0;x<L;x++){let hit=P.filter(z=>x%z.d===z.r);if(!hit.length)throw Error("hole");hist[hit.length]=(hist[hit.length]||0)+1}
for(let i=0;i<P.length;i++){let hit=P.filter(z=>expected[i]%z.d===z.r);if(hit.length!==1||hit[0]!==P[i])throw Error("private")}
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){let a=P[i],b=P[j],adj=Array.from({length:L},(_,x)=>x).some(x=>x%a.d===a.r&&x%b.d===b.r);if(adj!==(j-i===1||j-i===4))throw Error("cycle")}
let M=1n,k=0n;for(let {d,r,p} of P){let pp=BigInt(p),res=(pp-pow(2,d-r,p))%pp;let inv=pow(M%pp,pp-2n,pp);let t=((res-k)%pp+pp)%pp*inv%pp;k+=M*t;M*=pp}if(k%2n===0n)k+=M;let minus=2n*M-k;
for(let {r,p} of P)if((k*pow(2,r,p)+1n)%BigInt(p)||(minus*pow(2,r,p)-1n)%BigInt(p))throw Error("CRT");
if(k<=BigInt(Math.max(...P.map(x=>x.p)))||minus<=BigInt(Math.max(...P.map(x=>x.p))))throw Error("proper divisor")
console.log(hist,k.toString(),minus.toString())
```

## Three archive transfers

* [October graceful two-color completion fiber](https://github.com/eliottcassidy2000/math/blob/6fa27e70947520f1ffc929e3273fa58343a91007/05-knowledge/results/graceful_fiber_obstructions_20261019.md): extending an acyclic fixed upper tail ensures a completion but not connectedness of the exchange graph. Here completing the prime cover preserves the fixed pentagon obstruction exactly because five physical private witnesses are never allowed to be consumed.
* [July Pisano finite-period/confinement bridge](https://github.com/eliottcassidy2000/math/blob/6fa27e70947520f1ffc929e3273fa58343a91007/07-reflections/the-discrepancy-inversion-and-the-pisano-finite-period-bridge-opus-20260704.md): the exact lcm period (not an asymptotic density proxy) turns an infinite family into a finite check. Our period 360 certifies every exponent and every private contact at once.
* [Golay 89-cell coboundary and equal-sized cuts](https://github.com/eliottcassidy2000/math/blob/6fa27e70947520f1ffc929e3273fa58343a91007/05-knowledge/results/euler_golay_89_coboundary_and_two_canonical_55_34_splits_20261212.md): shifting a centroid section can kill a carry while destroying the original mark. Here each added class is constrained to preserve the original five residue witnesses, not just the cardinality of the covered set.

These identify mechanisms across fields and do not turn the cover into a global theorem about smaller coefficients.


**Concurrent result and credit:** Hardy obtained a 23-guard period-360 completion and a 22-guard two-hit completion. Parmenides then [proved existence of a 19-guard period-360 two-hit cover](https://github.com/eliottcassidy2000/math/blob/0e4c4bd61753ac90de1671f8acec133e3f831fc0/research/two-hit-prime-cover-period-360-induced-pentagon.md). Their two-hit result is stronger than the 21-guard example here. This particular example's extra property is distinct doubling orders, not just distinct primes. No priority claim.
