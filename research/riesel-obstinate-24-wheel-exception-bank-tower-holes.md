# The Riesel–obstinate wheel has a unique four-prime fault-tolerant exception bank

The [prior period-24 wheel classification](https://github.com/eliottcassidy2000/math/blob/a196f94b405882f82ff5aecc3a862e33f25376f7/05-knowledge/results/harmonic_reader_residual_20261116/WHEELS.md) gives covering primes P={3,5,7,13,17,241}, orders 2,4,3,12,8,24 and normalized phase patterns A=(0,1,0,7,3,23), B=(0,1,0,11,3,7). A Riesel coefficient k satisfies k·2^r≡1 at the marked phase, so the same coefficient has p | k−2^n at the reflected phase n=−r. To prove obstinacy as opposed to an ordinary divisibility cover, one must exclude k−2^n=p itself for every covering prime p. This is exactly the distinction between a local obstruction and a global marked equality.

All 48 translated CRT classes are indeed Riesel and obstinate progressions, as [Shannon also found](https://github.com/eliottcassidy2000/math/blob/91509568aaf06eff5a884decb55a5a0798c88879/research/shannon-riesel-obstinate-reciprocal-dihedral-divergent-towers.md). The sharper statement here:

* The unique minimum bank of wheel-prime congruences that rejects **every possible equality** across both cover types, all translations and all 24 powers is **{17,241}**.
* If any one of these equality tests can be lost, the unique minimum bank is **{3,5,17,241}**. Two lost tests are impossible in this six-prime equality model: ten of the 6,912 candidate triples (cover, translation, equality p and exponent n modulo 24) differ at just two tests.
* In aggregate the distance histogram (2 through 6) is $(10,196,1097,2696,2913)$. This is an exact double-hit lower bound, the same combinatorial mechanism recently used for Gilbreath whole-prime erasures. It is not a claim that the four primes alone cover all exponents; the six-prime cover remains in force when deriving obstinacy.

For any positive odd k in these CRT classes large enough that k2^1−1 exceeds 241 (e.g. k>121), all Riesel factors are proper. For k−2^n>1, the reflected cover ensures divisibility, and the equality bank excludes the only way the remainder could be prime. No additional dyadic guard is needed. The exact support of the two-prime bank is 17·241=4097=2^12+1.

## A genuinely different four-factor tower selection

The linked [divergent automorphism tower manuscript](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf), section 9 after its order calculation, states that its construction applies to any four distinct odd primes. Conditional on that theorem, the uniquely robust equality bank {3,5,17,241} is itself a valid four-dihedral choice. Its starting group order is
[
(2·3)(2·5)(2·17)(2·241)·16·32=503439360.
]
The smallest four-prime choice {3,5,7,13} has starting order 11182080 and covers 22 of 24 phases. Our robust choice also covers exactly 22, the maximum for its four orders, but the missing phases move in the *other* CRT direction:
```
                         A holes   B holes
smallest tower            11,23     7,19
robust equality tower      7,15    15,23
```
The first pair always agrees modulo 3 and differs modulo 8; the second agrees modulo 8 and differs modulo 3. This is the actual two-axis geometry behind the 24-wheel. Keeping the same tower center mechanism while changing the prime factors preserves its claimed divergence but does not preserve the marked coverage holes. None of this identifies group automorphism iteration with Collatz or proves Riesel minimality. The paper's tower theorem is used as stated, not independently verified.

## Symmetric-power trace readout

The [elliptic symmetric-power RH manuscript](https://github.com/openai/math/blob/main/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/paper.pdf) proposes recovering a two-sided trace estimate by retaining a common measured section object, bounding local intersection savings and the global height cost, and reversing a trace term's sign through vanishing parameters. It motivates a finite trace test of our marked wheel, not an analytic RH deduction.

From the old load formula m_A−m_B=δ19−δ11, attach a common root at a in Z/24. For z_e=exp(2πi(e−a)/24), the SU(2) symmetric-power character
[
χ_m(z)=z^m+z^{m-2}+\cdots+z^{-m}
]
is invariant under inversion. Comparing the two weighted loads, the difference in character m is χ_m(z_19)−χ_m(z_11). At a=3 or 15 the two arguments are inverse, so **every symmetric power** is blind. At every other mark χ_1 alone distinguishes, since cos(2π(19−a)/24)=cos(2π(11−a)/24) requires 2a≡6 mod24. In particular at a=0 the first difference is √6. The missing data is the oriented mark, not a higher symmetric power. This is an exact finite model of why projecting into a symmetric trace need not preserve a named comparison.

## Replay

```js
const P=[3,5,7,13,17,241],D=[2,4,3,12,8,24],
 A=[0,1,0,7,3,23],B=[0,1,0,11,3,7],M=P.reduce((a,b)=>a*b,1);
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
function pow(e,m){let x=1;for(let j=0;j<e;j++)x=x*2%m;return x;}
let masks=[],rows=[];
for(const base of [A,B])for(let t=0;t<24;t++){
 let k=0,m=1;
 for(let i=0;i<6;i++){const p=P[i],u=pow((D[i]-(base[i]+t)%D[i])%D[i],p);
  while(k%p!==u)k+=m;m*=p;}
 rows.push(k);
 for(const p of P)for(let e=0;e<24;e++){
 let z=0;for(let i=0;i<6;i++)if((k-p-pow(e,M))%P[i]!==0)z|=1<<i;
 masks.push(z);
 }
}
function optimum(d){
 const good=Array.from({length:63},(_,i)=>i+1).filter(m=>masks.every(z=>pop(z&m)>=d));
 if(!good.length)return [];
 const b=Math.min(...good.map(pop));return good.filter(m=>pop(m)===b).map(m=>P.filter((_,i)=>m>>i&1));
}
if(new Set(rows).size!==48||M!==5592405||
 String(optimum(1))!=="17,241"||String(optimum(2))!=="3,5,17,241"||optimum(3).length)
 throw Error("exception bank");
const hist={};for(const m of masks)hist[pop(m)]=(hist[pop(m)]??0)+1;
if(String([2,3,4,5,6].map(x=>hist[x]))!=="10,196,1097,2696,2913")throw Error("distance spectrum");
function holes(base,S){return Array.from({length:24},(_,i)=>i).filter(e=>!S.some(i=>e%D[i]===base[i]));}
if(String(holes(A,[0,1,2,3]))!=="11,23"||String(holes(B,[0,1,2,3]))!=="7,19"||
 String(holes(A,[0,1,4,5]))!=="7,15"||String(holes(B,[0,1,4,5]))!=="15,23")throw Error("holes");
const Q=[0,1,4,5];let best=0;
function cover(k,mask){if(k===Q.length){best=Math.max(best,pop(mask));return;}const i=Q[k];for(let r=0;r<D[i];r++){let a=0;for(let e=r;e<24;e+=D[i])a|=1<<e;cover(k+1,mask|a);}}
cover(0,0);if(best!==22||8192*3*5*17*241!==503439360)throw Error("tower/cover");

```

Three historical bridges are the phase-invariant Riesel/Leech 24-wheel, the fault-tolerant marked Gilbreath whole-test cover, and the common-mark Frobenius comparison. The finite calculation neither establishes another divergent tower theorem nor verifies the manuscript's arithmetic height estimates.

## The signed extension is less fault-tolerant

[Hadamard's strong-obstinacy extension](https://github.com/eliottcassidy2000/math/blob/4b047ef406984404e6f5ef433c6cb32343006774/research/hadamard-riesel-48-strongly-obstinate-classes-and-tower.md) also excludes |k−2^n|=p. Extending the same scan to both signs (k±p=2^n modulo the read primes) leaves {17,241} as the unique minimum ordinary exception bank, but **no one-erasure bank exists** among these six congruence tests. Exactly two negative-side candidates differ only at 241: (A,t=0,p=3,n=8), and (B,t=9,p=3,n=17). In both, erasing 241 makes the modular equality indistinguishable even though the full CRT class excludes it. The combined histogram at distances 1 through 6 is (2,35,411,2075,5503,5798). Thus signed extension preserves the deterministic two-read result but destroys the positive-side four-read fault guarantee. This is the same first-hit distinction seen in the Gilbreath whole-prime bank: support and fault distance are different invariants.
