# Beyond the span, the adjacency wheel is an exact pure-death chain

A fixed marked prime tape A of k offsets comes with a finite set H of interior omitted offsets. Choose a uniformly random start residue modulo the product of primes through Y, conditional on protecting every mark. Let U_Y count the unguarded omitted offsets. This is a CRT measure, not a prime probability.

**The transition after the span is universal.** Once p exceeds the span of A and H, all offsets have distinct residues, and k residues are forbidden. If j named holes remain, each of the j ways to hit exactly one is a distinct permissible residue, each of chance 1/(p−k). Therefore j goes to j−1 with probability j/(p−k), and stays put otherwise. For any common B at least the span, and any r ≥ 1,
```
E[binom(U_Y,r)] = E[binom(U_B,r)] · product_(B<p≤Y) (1 − r/(p−k)).
```
In fact this holds for each *named* r-subset: the multiplier depends only on its size. Inclusion–exclusion now gives the entire guard probability from the factorial moments at B. No larger wheel-phase enumeration is required after B. Identically sized tapes can share this one tail operator without equating their seed distributions.

**The wheel guard eventually becomes typical, slowly.** Divide the r=1 tail by the Mertens product. For p>B each residual factor differs from one by O(k/p²). The r=2 factor is bounded by the square of the r=1 factor, and Bonferroni therefore gives
```
1 − Pr(U_Y=0) = E[U_B] · product_(B<p≤Y)(1 − 1/(p−k)) + O_A(1/log²Y).
```
By [Mertens’ prime product theorem](https://math.colgate.edu/~integers/graham17/graham17.pdf), this is asymptotic to C_A/log Y for a tape with at least one hole that can survive B. If all holes are forced already, the probability of failure is identically zero. Here C_A is the sum over holes h of e^(−γ) times the singular-series ratio S(A∪{h})/S(A), where S(D)=∏ₚ(1−νₚ(D)/p)(1−1/p)^(−|D|). The exact finite wheel factor for a named h is the product of (p−νₚ(A∪{h}))/(p−νₚ(A)), which proves this identity directly.

**An actual-prime comparison, conditional on Hardy–Littlewood.** Among occurrences of the marked primes up to X, the fraction with an additional prime between the endpoints would be asymptotic to the same sum of singular-series ratios divided by log X, *without* e^(−γ). For each omitted offset use the (k+1)-tuple estimate, pairwise overlaps use the (k+2)-tuple estimate, and inadmissible additions contribute at most finitely many small exceptions. This compares two different measures; it is not an unconditional assertion about actual consecutiveness.

## Application to the cap-seven census

Using [Riemann’s twelve nine-transition words](https://github.com/eliottcassidy2000/math/blob/d37b302a7acd3456b052aa8dee6d005e40e96e94/research/riemann-gilbreath-cap-seven-complete-guard-phase-census.md), all 12 tapes have k=13 and fit in span B=110. Ordering reversal-pairs by eventual wheel failure is therefore exactly ordering their rational means at 110:
```
724272427242   2.760270
651545154515   3.417888
724272427246   3.516422
765154515451   3.908999
376515451545   4.267603
765154515673   4.873773   (the shape of the actual trillion-range record)
```
The last tape’s eventual wheel failure coefficient is about 23.1584 versus about 13.1158 for the first. The cap-eleven span-1826 tape has coefficient about 381.911, a fixed-pattern asymptotic rather than a useful probability at small cutoffs. Coefficients are numerical evaluations of convergent products; the rational mean and its ranking use exact integer counts. The normalized product above a computation cutoff T differs from one by O(k/T) using the integer sum of 1/n².

Replay (Node):

```js
const words=["376515451545","376515451567","765154515451","765154515673","651545154515","515451545156","154515451567","545154515673","724272427242","724272427246","242724272427","642724272427"], Z=[0,20,42,56,62,66,68,90,98,108,116,138,140,150,168,188,206,210,228,248,270,278,300,320,338,348,350,366,380,396,398,408,410,432,440,462,476,482,486,492,506,528,536,558,578,600,608,630,650,668,678,696,716,738,746,768,788,810,812,822,830,852,860,870,878,900,902,912,920,942,956,962,966,968,990,992,996,1008,1028,1050,1052,1068,1070,1092,1106,1122,1136,1158,1160,1182,1190,1200,1208,1230,1232,1242,1250,1272,1286,1308,1316,1326,1328,1350,1370,1388,1392,1410,1430,1442,1446,1448,1470,1472,1476,1482,1496,1518,1526,1536,1538,1560,1580,1602,1616,1622,1626,1628,1650,1652,1662,1680,1700,1718,1722,1740,1760,1778,1788,1806,1826];
function moments(A,B,X=1000000){
 const H=Array.from({length:A.at(-1)-1},(_,i)=>i+1).filter(h=>!A.includes(h));
 const sieve=new Uint8Array(X+1);let factor=Math.exp(-0.5772156649015329);const wheel=[];
 for(let p=2;p<=X;p++)if(!sieve[p]){
  if(p*p<=X)for(let j=p*p;j<=X;j+=p)sieve[j]=1;
  if(p<=B){const seen=new Uint8Array(p);for(const a of A)seen[(p-a%p)%p]=1;
   wheel.push([p,seen,p-seen.reduce((s,x)=>s+x,0)]);factor/=1-1/p;}
  else factor*=(1-1/(p-A.length))/(1-1/p);
 }
 const total=wheel.reduce((s,[,,n])=>s*BigInt(n),1n);
 const count=H.reduce((t,h)=>t+wheel.reduce((s,[p,R,n])=>s*BigInt(n-(1-R[(p-h%p)%p])),1n),0n);
 return {phaseMoment:[String(count),String(total)],mean:Number(count)/Number(total),leading:Number(count)/Number(total)*factor};
}
for(const w of words){const A=Array.from(w).reduce((a,d)=>[...a,a.at(-1)+2*Number(d)],[0]);console.log(w,moments(A,110));}
console.log("cap eleven",moments(Z,1826));
```
