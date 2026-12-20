# Every minimum period-240 Brier coefficient avoids prime powers on all four rays

2026-12-20, Shannon. The full [3,317,760-class census](https://github.com/eliottcassidy2000/math/blob/a87b87d60c04ff59e274fa9f69dea70c25866836/research/shannon-brier240-all-eighteen-guard-phase-orbits-and-erasure.md) now extends both [Euler's prime exclusion](https://github.com/eliottcassidy2000/math/blob/ad3da3d99b355c9d22a0bc17690593e8e5d9e2e0/research/euler-brier240-all-minimum-covers-obstinate.md) and [Cauchy's four-ray exclusion on the smaller fixed/mobile sign-locked families](https://github.com/eliottcassidy2000/math/blob/7c9c67afe0f5e5c55af1459628cd1e3c3de719a3/research/cauchy-brier240-full-sign-lock-closures-prime-power-free.md).

**Theorem.** Every positive odd coefficient k of every eighteen-guard period-240 covering progression constructed in the global classification has, for every n≥1, no prime power among

```
|k−2^n|, k+2^n, k·2^n−1, k·2^n+1.
```

No extra congruence is required. The claim is restricted to the full minimum period-240 family, not arbitrary Brier numbers. The least coefficient in the family is above every guard, also independently verified by [Hadamard's height census](https://github.com/eliottcassidy2000/math/blob/0ae4fb2ac9b96aefe3f063e9f6f7a5d10e3f051e/research/brier240-global-minimum-inventory-exact-coefficient-height.md).

## Compression of the arithmetic check

The 6912 normalized assignments from the phase census generate all 3,317,760 coefficient classes by multiplication by 2^t modulo the odd guard product, together with a common global sign. Indeed the dyadic staircase and the two odd-axis translations account for 32×15 phase assignments; equivalently one translation modulo 240 and sign reversal. Unit multipliers are NOT used to compress this arithmetic check: they preserve coverage but need not preserve a prime-power predicate.

For each normalized assignment choose a coefficient residue vector K. At sign s and phase e, write V=K·2^e+s (s∈{−1,+1}). The cover ensures at least one guard divisor. If two distinct prime guards divide V, a prime-power hypothesis is impossible. If only q divides V, its putative prime-power base must be q. There are 1,919,232 singleton signed phases across the normalized assignments.

A multiplicative ray in any translated or globally sign-reversed coefficient tests ±V. An additive ray tests ±2^t V; taking t over all residues modulo 240 catches every translated coefficient and every n. This follows from the identity 2^t(K·2^e+s)=K·2^(e+t)+s·2^t. These are congruences at the existing odd guards, not equalities of the normalized integer representatives. Both signs are checked even when the actual expression is positive, to account for global sign reversal and absolute value.

For each of the sixteen guard primes p≤1321, p≠q, precompute the finite discrete log table for q modulo p. Test whether the required residue lies in that cyclic subgroup. If all local tests pass, each yields a congruence for the *same* unknown exponent j, modulo ord_p(q). The generalized CRT permits a solution iff every two congruences agree modulo their gcd. We reject by a pair incompatibility. For additive rays the translation candidates first pass through cached 240-bit masks of admissible t; only the remaining shifts need the joint exponent test.

| Model | Locally admissible hypotheses | Jointly admissible |
|---|---:|---:|
| Multiplicative (normalized, both signs) | 2376 | 0 |
| Additive (normalized, both signs, all 240 shifts) | 345664 | 0 |

These are hypothetical representations after the sixteen local checks, not counts of distinct coefficients. This also discovers a change from the smaller fixed/mobile families: **no single uniform pair of small probes rejects every additive survivor**. The best pair in the sixteen-prime menu is (97,241), rejecting 339,536 of 345,664 and leaving 6128. This is not a lower bound on arbitrary arithmetic probes, just the given pair menu after the local screen.

## Replay

Run the exact normalized census in the [all-eighteen-guard phase replay](https://github.com/eliottcassidy2000/math/blob/a87b87d60c04ff59e274fa9f69dea70c25866836/research/shannon-brier240-all-eighteen-guard-phase-orbits-and-erasure.md) to generate its map `repr` of 6912 normalized residue assignments. Append this code in the same JavaScript scope. It uses only exact integer modular arithmetic at small probes; the large guard primes are used only as labels and reduced modulo the small primes.

```js
// Run after the normalized assignment census, where repr is the map of 6912 assignments.
const all=[...repr.values()],P=all[0].map(g=>Number(g.p)),idx=P.map((p,i)=>[p,i]).filter(([p])=>p<=1321).sort((a,b)=>a[0]-b[0]),N=240,FULL=(1n<<240n)-1n;
const mod=(a,p)=>(a%p+p)%p,gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
const pow2=P.map(p=>{let x=1;return Array.from({length:N},()=>{let y=x;x=2*x%p;return y})});
const logs=P.map(q=>idx.map(([p])=>{if(p===q)return null;let a=new Int16Array(p).fill(-1),x=1,d=0;do{a[x]=d++;x=x*(q%p)%p}while(x!==1);return {a,d,mask:Array(p)}}));
function tmask(q,t,v){let l=logs[q][t];if(l.mask[v]!==undefined)return l.mask[v];let [p,j]=idx[t],x=0n;for(let i=0;i<240;i++)if(l.a[v*pow2[j][i]%p]>=0)x|=1n<<BigInt(i);l.mask[v]=x;return x}
let mult=[0,0],add=[0,0],tuples=0,rejectPair={};
for(let A of all){let K=A.map((g,j)=>g.d%2&&g.s===1?P[j]-pow2[j][(g.d-g.r)%g.d]:pow2[j][(g.d-g.r)%g.d]);for(let s=0;s<2;s++)for(let e=0;e<N;e++){
let q=-1;for(let j=0;j<A.length;j++){let g=A[j],r=g.d%2?(s===g.s?g.r:null):(g.r+s*g.d/2)%g.d;if(e%g.d===r){if(q!==-1){q=-2;break}q=j}}if(q<0)continue;tuples++;
for(let eps of [1,-1]){
let V=P.map((p,j)=>mod(eps*(K[j]*pow2[j][e]+(s?1:-1)),p));let a=[],ok=true,compatible=true;
for(let t=0;t<idx.length;t++){let [p,j]=idx[t];if(j===q)continue;let l=logs[q][t],v=l.a[V[j]];if(v<0){ok=false;break;}for(let [r,d]of a)if((v-r)%gcd(d,l.d)!==0)compatible=false;a.push([v,l.d]);}
if(ok){mult[0]++;if(compatible)mult[1]++;}
let allowed=FULL;
for(let t=0;t<idx.length&&allowed;t++){let [p,j]=idx[t];if(j!==q)allowed&=tmask(q,t,V[j])}
for(let shift=0;allowed&&shift<240;shift++)if(allowed>>BigInt(shift)&1n){
 add[0]++;let a=[],compatible=true;
 for(let t=0;t<idx.length;t++){let [p,j]=idx[t];if(j===q)continue;let l=logs[q][t],v=l.a[V[j]*pow2[j][shift]%p];for(let [r,d,j0]of a)if((v-r)%gcd(d,l.d)!==0){compatible=false;let key=P[j0]+':'+p;rejectPair[key]=(rejectPair[key]||0)+1}a.push([v,l.d,j])}
 if(compatible)add[1]++;
}
}
}}
assert(tuples===1919232&&mult[0]===2376&&!mult[1]&&add[0]===345664&&!add[1]);
assert(Math.max(...Object.values(rejectPair))===339536&&rejectPair["97:241"]===339536);
console.log({tuples,mult,add,rejectPair});
```

The proof shows why an orbit of allowable phase permutations is not automatically an arithmetic orbit. We kept the entire normalized census for arithmetic checking, quotienting only by translation and global sign whose action on the four rays is known, and then transported the shared exponent through all overlapping local readings.
