# One-mark Pascal wheels: a physical gap-height obstruction

The [sharp single-prime cutoff](https://github.com/eliottcassidy2000/math/blob/9e7a3e37dc0f47b7c70b66d6ad8f5e146f1dae6e/research/gilbreath-pascal-wheel-one-mark-exact-quadratic-construction.md) allows the gap letters to change with the prime. Here the same positive integers must serve every wheel. The cost is a primorial constraint, not just a bound on the number of gap slots.

Take a filler gap F>0 and two different marked gaps a,b>0. Each block has k repeats of a period of length R≥4, with the same one marked position (arbitrary offset). The two blocks may have independent starting residues, but each must miss some residue modulo each tested prime. Let H=max(F,a,b), C=R+k−2, and P(x) be the product of primes ≤x. If all primes through C are tested, then
```
P(R) | F,
P(C)·P(min(R,k+1)) | F·|a−b|.
```
In particular H²> P(C)·P(min(R,k+1)); assigning each prime to F or the letter difference gives a sometimes stronger discrete bound. It is an obstruction even for independently placed blocks, hence also for the stricter adjacent-block model. For a block of actual primes all exceeding C, the same wheel conditions necessarily hold. No assertion is made about existence of actual primes realizing the patterns.

## Exact local rule for primes through C

* For p|F, a block visits just the first k+1 multiples of its marked gap (up to translation). Therefore for p≤k+1 both a,b must vanish mod p, and for p>k+1 there is no condition.
* For p∤F and p≤R, even one full interior run of fillers covers the wheel.
* For p∤F and R<p≤C, both returns (R−1)F+a and (R−1)F+b must vanish mod p, and that suffices. In fact the k−1 complete runs, each of R consecutive residues after normalizing the step F, are translates along the return. A nonzero return yields at least min(p,R+k−2) sites by Cauchy–Davenport. A zero return simply revisits the same at most R sites.

Hence every p≤C divides F or a−b. For p≤min(R,k+1) it divides both. This is the overlapping prime support that is invisible when the letters are chosen separately modulo each p.

## Exact costs at R=k=8

* Through C=14, the least H is **2,940**. All three gaps are multiples of 210. Below 2,940, the filler would have to be 2,310 or 2,730: its quotient by 210 is at most 13 and must include either 11 or 13 unless both marks coincide modulo both (which needs difference at least 210·11·13). If F=2,310, the mark difference is at least 2,730, and the smaller mark is at least 210. If F=2,730 the marks satisfy a/210≡b/210≡8 mod 11, making their least possible pair 1,680 and 3,990. At the minimum take (F,a,b)=(2,310,210,2,940).
* Through **every prime ≤65**, the exact least H is **215,040**. A minimum witness is (F,a,b)=(180,180,118,650,215,040), with the mark at offset zero. Every prime larger than 65 automatically misses an address in either 65-vertex block, so this is also the exact bound for individually admissible tuples for every prime. It is not a bound for adjacent starts or a construction of consecutive primes.

The second claim uses a finite exhaustive replay. For each prime and local pair (F,a), the eight-bit mask records offsets that miss a residue. For fixed F scan marked gaps in increasing order: the first repeated offset gives the two smallest distinct legal marks at that offset. Search in units of 210 and prune only once F or the second mark meets a verified upper bound. Replaying the actual addresses separately certifies the witness.

```js
const primes=[11,13,17,19,23,29,31,37,41,43,47,53,59,61],N=8192; const tables={}; for(const p of primes){const T=new Uint8Array(p*p);const seen=new Uint16Array(p);let stamp=0;for(let f=0;f<p;f++)for(let a=0;a<p;a++)for(let j=0;j<8;j++){stamp++;let z=0,ct=1;seen[0]=stamp;for(let i=0;i<64&&ct<p;i++){z=(z+(i%8===j?a:f))%p;if(seen[z]!==stamp){seen[z]=stamp;ct++;}}if(ct<p)T[f*p+a]|=1<<j;}tables[p]=T;}
function scan(ps,N){let best=N+1,witness=[];for(let f=1;f<best;f++){const first=Array(8).fill(0);for(let a=1;a<best;a++){let mask=255;for(const p of ps){mask&=tables[p][f%p*p+a%p];if(!mask)break;}for(let j=0;j<8;j++)if(mask>>j&1){if(!first[j]){first[j]=a;continue}const h=Math.max(a,f);if(h<best){best=h;witness=[f,first[j],a,j];}break;}}}return {best,witness}}
const t=scan(primes,N);if(t.witness.length)for(const p of [2,3,5,7,...primes])for(const a of t.witness.slice(1,3)){let z=0,S=new Set([0]);for(let i=0;i<64;i++){z=(z+210*(i%8===t.witness[3]?a:t.witness[0]))%p;S.add(z)}if(S.size===p)throw Error("address proof failed");} if(t.best!==1024||scan([11,13],100).best!==14)throw Error('cutoff');
console.log(scan([11,13],100),t);
```
