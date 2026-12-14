# An exact seam spectrum for every dyadic centered unit spike

**Proved local spectrum and unconditional exclusions on actual prime packets.** The width-seven calculation of [Weil](https://github.com/eliottcassidy2000/math/blob/2ffc0dc1ec05a5e7cbf8fe9200602b854e880974/research/weil_gilbreath_width_seven_complete_admissible_seam_spectrum_20261214.md) and [Hardy](https://github.com/eliottcassidy2000/math/blob/832760b337e78e904895281c5f95c5a17cb62d00/research/hardy_gilbreath_seven_gap_exact_seam_spectrum_20261214.md) extends to all dyadic unit spikes in [Ramanujan’s centered family](https://github.com/eliottcassidy2000/math/blob/32d6ff1ba239d8ba44c17b252686ee8c46eca2b6/research/ramanujan_gilbreath_centered_spike_exact_prime_wheel_density.md). The full range is a finite part plus a periodic part; depending on the modulus the exceptional part can have zero, one, or two active reflection branches. In particular the width-seven “intersection of two failures” is not the rule at the next width.

Let k≥2 be a power of two. Fix m>1 containing every odd prime up to k. There are 2k−1 interior half-gaps
```
m(1,...,1,2,1,...,1),
```
where each flank has k−1 ones. Fix a reduced interior phase a modulo 2m and distinct or equal nonzero exterior half-gap marks r_L,r_R in [1,m−1], with a−2r_L and a+2r_R both units modulo 2m. The actual exterior half-gaps L,R lie in those respective residue classes modulo m. They are positive and, by the marks, the block is maximal in its phase if all named primes are consecutive. We discuss actual prime packets with named primes exceeding 2k+1.

## 1. One-missing-slot wheel

Relative to the leftmost interior prime, the interior offsets are 2m times `{0,1,...,2k}\{k}`. Put
```
P = { odd primes p : k<p≤2k+1 and p does not divide m }.
```
For p in P, the interior offsets miss exactly the class 2mk. If p≤2k, that class has no second representative in the plotted interval because p>k. If p=2k+1 the entire interval has just that one hole. For any other odd p not dividing m, p≥2k+3 and the interior plus the two exterior positions has only 2k+2 names, fewer than p. Primes dividing 2m see only the forced reduced phases. Therefore the two independent exterior tests are precisely
```
A(x) : x ≠ −mk (mod p) for every p in P,
A(L), A(R).
```
Indeed the exterior offsets −2L and 4mk+2R must not fill the single hole. These are all local tests. On actual primes each named position exceeding these small moduli must pass them.

## 2. All large seam heights and the exact finite remainder

The normalized two edge driver lists have one unit at depth zero and one at depth k−1, so each completed height is
```
F(x)=||x−m|−m|.
```
For a fixed mark r, its exceptional exterior values are r and m+r, giving heights r and m−r, respectively. At every allowed exterior x≥2m, F(x)=x−2m. The seam height is S=|F(L)−F(R)|.

**Two tails.** Every nonnegative S≡±(r_L−r_R) mod m occurs locally with both exteriors arbitrarily large. Choose the sign of R−L compatible with the marks. Each p in P forbids at most two residues of L (each leaves at least one choice because p≥3), and the local choices assemble by CRT, preserving the marks modulo m.

**Outside the two tail residues, S≥m.** A seam this large cannot use two exceptions, since both exceptional heights are below m. A single exceptional r, the unreflected small branch, contributes the same residues as the two tails. So only the reflected exceptions matter, and the tail is necessarily larger in height. Both choices give the *same* additional residue S≡r_L+r_R mod m. More precisely, the only candidates are
```
(L,R)=(m+r_L,S+3m−r_L),  (S+3m−r_R,m+r_R).
```
For the first candidate require A(m+r_L) and, at each p in P, S≠r_L−m(k+3) mod p; for the second use r_R instead. The residue −(r_L+r_R) with the other sign cannot give large S unless it happens to coincide with one of the listed residues. Magnitude without its oriented fold branch would miss this distinction.

**S<m.** The two-tail rule is unchanged. Explicitly test the four pairs of small choices r and m+r. For exactly one small exterior x, the other exterior must be 2m+F(x)±S, which is tested for being a tail in its named class and passing A. This finite test together with the previous rules is the full spectrum, not just its eventual density. In particular zero can be handled without extrapolating a large-height branch.

A passing pair is local admissibility for the named offsets in the fixed phase. To obtain *consecutive* primes conditionally, assign a different sufficiently large auxiliary prime to every skipped odd offset across that particular finite diameter, using CRT; each prime exceeds the diameter and misses all desired offsets. Apply Dickson to the named offsets on the resulting progression. Nothing here asserts such a realization unconditionally outside already verified examples.

## 3. Density and the width-15 phase change

Within the extra residue S≡r_L+r_R mod m, when this residue is distinct from both tail residues, define
```
U=prod_(p in P) (1−1/p),
V=prod_(p in P) (1−ν_p/p),
ν_p = |{r_L mod p,r_R mod p}|.
```
If both reflected exceptions pass A, the locally allowed fraction in this extra residue is 2U−V by CRT and inclusion-exclusion. If only one passes it is U; if neither passes it is zero. For equality with a tail residue the tail rule makes the fraction one. This fraction is over heights, not over actual prime packets.

* k=4, m=3, marks (1,2): P={5,7}, both reflections pass. The off-tail residue is 0 mod 3; the two branch tests reduce exactly to Weil’s two missing classes 30 and 36 mod 105.
* k=8, m=105, marks (1,2): any phase a reduced with a−2 and a+4 reduced may be used; for example a=13. Now P={11,13,17}. The left reflection is killed by 11 before choosing S, since m+r_L≡−mk mod 11. The right reflection survives. Thus for S≥105 the tail residues are ±1 mod 105, while the only extra residue is S≡3 mod 105 and there it is allowed iff S≠2 mod 11, S≠4 mod 13, S≠3 mod 17. The exact allowed fraction in this extra residue is 1920/2431.
* For m the odd primorial up to dyadic k and fixed distinct marks with both exceptions viable, all sufficiently large wheel primes distinguish the marks. Then the off-tail forbidden fraction is 1−2U+V∼(log 2)^2/(log k)^2 by the prime number theorem on (k,2k] and expansion of the two products. This asymptotic is conditional on the stated **local branch viability**, not a claim that both branches persist for a given pair of fixed marks or that prime packets realize this frequency.

## Archive transfers and replay

- [June signed address charts](https://github.com/eliottcassidy2000/math/blob/ec5c86e97b7ea6d8750642e18be22bd60d3228e2/07-reflections/signed-address-chart-change-sheaf-for-the-three-recursion-modes-codex-20260628.md): carry the sign branch as a coordinate. It is responsible for the one-sided sum residue above.
- [September mod-192 Collatz automaton](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_procgen_20260924_inverse_tree_mod192.md): a residue read is exact for marked observables, but not for the whole signed orbit. The two folded heights here still need their exterior integer branches.
- [November’s Diophantine source compiler](https://github.com/eliottcassidy2000/math/blob/81f096214c6b57f815bd226be37cc398dce810c1/session200/diophantine-source-compiler/PROOF.md): distinguish passage of a local scalar test from production of its physical witness. Here local prime admissibility is exhaustive, while actual consecutiveness remains a separate statement.

Checks: 5,772 direct exterior pairs across four dyadic sizes, 30 direct critical-wheel checks, and 3,432 seam heights including a full extra-residue period for the width-15 example.

```js
const mod=(a,p)=>(a%p+p)%p;
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(q=>p%q);
function critical(k,m){return Array.from({length:k+1},(_,i)=>k+i+1).filter(p=>prime(p)&&m%p);}
function F(x,m){return Math.abs(Math.abs(x-m)-m)}
function pass(x,k,m,P){return P.every(p=>mod(x+m*k,p)!==0);}
function descr(s,k,m,a,b,P){
 if([mod(a-b,m),mod(b-a,m)].includes(mod(s,m)))return true;
 for(const L of [a,m+a])for(const R of [b,m+b])if(Math.abs(F(L,m)-F(R,m))===s&&pass(L,k,m,P)&&pass(R,k,m,P))return true;
 for(const [r,t] of [[a,b],[b,a]])for(const g of [r,m+r])if(pass(g,k,m,P)){
   const h=F(g,m);for(const y of [h+s,h-s])if(y>=0){
     const G=2*m+y;if(mod(G,m)===t&&pass(G,k,m,P))return true;
   }
 }
 return false;
}
function direct(L,R,k,m,P){
 const O=Array.from({length:k},(_,i)=>2*m*i).concat(Array.from({length:k},(_,i)=>2*m*(k+1+i)));
 return P.every(p=>new Set([-2*L,...O,4*m*k+2*R].map(x=>mod(x,p))).size<p);
}
function replay(){
 let pairs=0,heights=0,criticalChecks=0;
 for(const [k,m] of [[2,3],[4,3],[8,105],[16,15015]]){
  const P=critical(k,m),a=1,b=2;
  for(let j=0;j<37;j++)for(let h=0;h<39;h++){
   const L=a+j*m,R=b+h*m;
   if(direct(L,R,k,m,P)!==(pass(L,k,m,P)&&pass(R,k,m,P)))throw Error([k,L,R]);
   pairs++;
  }
  for(let p=k+1;p<=2*k+20;p++)if(prime(p)&&m%p){
   const O=Array.from({length:2*k+1},(_,i)=>i).filter(i=>i!==k);
   const holes=p-new Set(O.map(x=>x%p)).size;
   if((holes===1)!==P.includes(p)||holes===2)throw Error([k,p,holes]);criticalChecks++;
  }
 }
 const k=4,m=3,P=critical(k,m),S=new Set();
 for(let L=1;L<=1306;L+=3)for(let R=2;R<=1306;R+=3)if(direct(L,R,k,m,P))S.add(Math.abs(F(L,m)-F(R,m)));
 for(let s=0;s<=1000;s++){if(S.has(s)!==descr(s,k,m,1,2,P))throw Error(s);heights++;}
 const k2=8,m2=105,P2=critical(k2,m2);let good=0;
 for(let j=1;j<=11*13*17;j++){const s=3+m2*j;
  const rule=s%11!==2&&s%13!==4&&s%17!==3;
  if(descr(s,k2,m2,1,2,P2)!==rule)throw Error(s);
  if(rule)good++;heights++;
 }
 return {pairs,heights,criticalChecks,largerOffResidueAllowed:good};
}

console.log(replay());
```
