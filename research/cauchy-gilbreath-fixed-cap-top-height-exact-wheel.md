# A sharp all-prime residue cutoff for fixed top-height cap

[Littlewood's Lucas wheel](https://github.com/eliottcassidy2000/math/blob/670a0b949f3349381c434e275497e04e27be96fa/research/littlewood-gilbreath-top-height-lucas-wheel-transfer.md) proves a wheel-105 cutoff unless 105 divides the cap. When 3 divides a fixed cap H≥3, the last **all-prime-admissible** depth, even when 105 divides H, has an exact formula.

Let P be the first odd prime not dividing H, B=P−2, and U=2^(1+floor(log₂ B))−1. For p an odd prime not dividing H let h_p be the representative in [1,p−1] of the inverse of H modulo p. Set
```
C_p = p−3          if h_p=1,
      2p−2−h_p     if h_p≥2;
D(H) = min(U, min C_p over odd p≤U+2 with p not dividing H).
```
There is a top-height admissible template at every depth 1 through D(H), and none later. For example D(105)=10, D(210)=8, D(315)=12, and D(1155)=15. At a fixed depth throughout this range, the allowed position of the unit step is determined by the bit-and test below; no probabilistic model is involved.

For completeness the other two cap classes are immediate on the 3-wheel: D(H)=0 if H≡1 mod 3, since no two steps fit, and D(H)=1 if H≡2 mod 3, since the two symbols must alternate and every depth-two entry vanishes. In the latter class the mixed two-step word passes every prime (three offsets total). Thus the depth formula together with these cases covers every H≥2.

## One unit step and two runs

The full extremal theorem (linked in Littlewood's note) restricts the raw positive half-gaps to {1,H}; positive-depth top height H−1 reads the H indicators by a Lucas XOR. In the mod-3 units, an H step is stationary and a unit step is possible only once along any path, from residue 1 to 2. With no unit step the apex is zero. Hence every admissible witness is H^a,1,H^b, with depth n=a+b and top height iff a & b=0. Indeed, replacing the word of all ones by the H-indicator word toggles just position a, and the binomial coefficient (n choose a) is odd exactly when a+b has no carries in binary.

For odd p dividing H the offsets occupy only two residue classes. Otherwise scale by H inverse and let x in [1,p−1] be the residue just before the unit step. The first run fits iff a+1≤x≤p−1. The next run fits iff y=x+h_p mod p is in [1,p−1−b]. The branch x+h_p<p is feasible exactly for a+b≤p−2−h_p; the wrapped branch x+h_p>p exists exactly when h_p≥2, a≤p−2, b≤p−2 and a+b≤2p−2−h_p. For the latter, intersect the integer intervals [a+1,p−1] and [p−h_p+1,2p−1−h_p−b]. The two branches therefore reduce to a≤p−2, b≤p−2, a+b≤C_p. This criterion is about whether the offset set misses at least one residue; the scale by 2 for ordinary gaps does not change it at odd p.

The single bound a,b≤B enforces the individual restrictions for all primes. For a & b=0 and these individual bounds, n=a+b can be exactly every integer ≤U: for positive n place the highest bit in a and all remaining bits in b. No higher bit is available in either summand. Every prime p>U+2 is automatic from the number of offsets. Combining gives the displayed formula. For each n>D(H), the exclusion for actual consecutive-prime windows applies whenever all their primes exceed U+2. Conversely, realizing an admissible template as an actual consecutive-prime window is conditional on Dickson's conjecture: assign each omitted offset a distinct guard prime larger than the span to force it composite via CRT, then apply Dickson on the resulting progression. No actual prime window or prime-2 wall result is claimed here.

## Exact replay

```js
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(q=>p%q);
function formula(H,limit=Infinity){
 let P=3;while((!prime(P)||H%P===0)&&P<=limit)P++;
 if(P>limit)return Infinity;
 const B=P-2;let N=2**(1+Math.floor(Math.log2(B)))-1;
 for(let p=P;p<=Math.min(N+2,limit);++p)if(prime(p)&&H%p){
 let h=1;while(H*h%p!==1)h++;
 N=Math.min(N,h===1?p-3:2*p-2-h);
 }
 return N;
}
function admit(H,a,b){
 let q=0;const w=[0];for(let i=0;i<a+b+1;i++){q+=i===a?1:H;w.push(q)}
 for(let p=3;p<=w.length;p++)if(prime(p)&&new Set(w.map(x=>x%p)).size===p)return false;
 return true;
}
let checks=0;
for(let H=3;H<=12000;H+=3){
 const N=formula(H);
 for(let n=1;n<=N+2;n++){
  let yes=false;
  for(let a=0;a<=n;a++) if((a&(n-a))===0&&admit(H,a,n-a)) yes=true;
  if(yes!==(n<=N)) throw Error([H,n,N]);
  checks++;
 }
}
if(checks!==22565) throw Error(checks);
```

The [period code for capped Gilbreath](https://github.com/eliottcassidy2000/math/blob/0ee24a9f561b4b657227ab3b04483162358c2f43/research/cauchy-gilbreath-depth51-four-lane-prime-parity-certificate.md) likewise separates a modular walk from its actual marked XOR. The [permanent Rule 172 chamber cut](https://github.com/eliottcassidy2000/math/blob/40e92f5cd1af04a6b282fc8f08004cd9f6b049c0/research/fermat-rule172-random-chamber-lattice-extreme-law.md) instead guarantees independent chambers; the two runs here are coupled by one residue and by disjoint binary digits.

## Exact drop at each dyadic depth

There is a simple unconditional cap-density consequence of the inverse test, complementary to [Lagrange's density with first excluded prime fixed](https://github.com/eliottcassidy2000/math/blob/b167697a43effd6cd700cd793d121c32f/research/lagrange-gilbreath-top-cone-cap-density-and-start-mass.md). For n≥2 put A=2^floor(log₂ n). Every p≤A+1 must divide H because otherwise one of the disjoint runs contains the bit A and is too long. At each odd p between A+1 and n+2, the number of allowed residues of H (including zero) is min(p−1,2p−2−n). This counts the allowed inverse residues exactly; the inverse 1 is never allowed in this interval. Their product gives the exact number of cap classes modulo the odd primorial through n+2. The highest-bit split works in every surviving class, so this counts caps without multiple counting of splits.

At the step from 2A−1 to 2A (A≥2 a power of two), the wheel modulus does not change: the only extra candidate prime is 2A+2, which is even. Every odd prime on that wheel is now forced into H, hence exactly **one** class survives. The fall in density is the exact factor
```
∏_(A+1 < p ≤ 2A+1, p prime) min(p−1,2p−2−(2A−1)).
```
At depth 15 to 16 this is 5·9·16=720: the same wheel of size 255255 goes from 720 cap classes to 1. This is a CRT census, not a prime-window frequency.

## Ambient versus attained cap at height H−2

For an **ambient** bound H≡1 mod 3, at every depth n≥2 the positive half-gap words reaching H−2 and passing mod 3 have actual maximum exactly H−1. Actual maximum below H−1 cannot produce that height, because the first differences are at most H−3. Actual maximum H is impossible by the [attained-cap mod-3 classification](https://github.com/eliottcassidy2000/math/blob/3a33d3f41895cab2fd0fbd53559d8b8e3b4ebb2b/research/lagrange-gilbreath-near-top-cycle-walk-mod-three.md). Conversely, if the maximum is H−1, then H−2 is precisely its top possible height. Thus the entire two-run formula transfers with cap H−1: the last all-prime-admissible depth in this ambient class is exactly D(H−1), not D(H).

This reconciles the attained-cap depth-two exclusion with [the modular ambient-cap cutoffs](https://github.com/eliottcassidy2000/abstract-structures/blob/efaeb2351b5bb7196ba4144b670178dc0a7283f2/abstract-concepts/gilbreath-unit-loss-mod15-permanent-early-cutoff.md). Those witnesses use maximum H−1. The transfer also handles H≡1 mod 15, outside that early-cutoff table: for ambient H=106, the last admissible depth at height 104 is 10, and for H=211 the last at height 209 is 8. These are template cutoffs; attainment as consecutive primes remains conditional.
