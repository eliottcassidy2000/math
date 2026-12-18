# First three-sector window for the depth-three Witt test

**Exact finite result.** At (p=5,e=2,m=2,g=1), the intersection of the three original local vanishing tests has first nonzero integral source weight **39**, with dimension **2** there. With equal named-slot weight caps, the least possible cap is **26**, even if no total-weight cap is imposed. The two-dimensional space at weight 39 already fits cap 26. This concerns the same exponent in all three sectors, not all exponent constraints in the full certificate.

## From the source to a finite calculation

Use [M01690, local submodules and slot caps](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-13/src/P/M01690.lean#L15-L37) and [M34780, three matrices](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-13/src/P/M34780.lean#L15-L42). By the [scaled-probe valuation and normal form](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8383e2be21273facf92cdd0b1a78efcfe56d2db1/sources/heraclitus-original-witt-depth-three-local-normal-form.md), the three sector tests each require raw order at least 25 in their own adapted coordinates. Underlying coordinate degrees are 1,5,25 in each slot; the corresponding raw orders are (2,5,0) in the collapsing slot and all zero in the other slot. The extra coordinate R first has weight 50. Below weight 50 the ordinary monomial test is exact: two tied leading residues in a common weight would first require the U1 exponent to differ by 10, as in the cited normal form.

In the identity and swap sector, first intersect two coordinate monomial conditions. Every surviving monomial has slot weight at least 13 on each side; moreover if a degree-25 digit occurs, its own slot must still carry at least 13 weight in the lower digits to pass its sector. Such a monomial has total weight at least 51. For the additional cap-25 exclusion, the total weight is at most 50, but each slot has U1 exponent at most 5. Thus even at weight 50 the monomial inequalities for each of the two sectors still hold exactly on that rectangle: no pair of distinct possible U1 exponents in one chart is 10 apart. This again excludes the top digit. Consequently in all windows used below the relevant intersection can be computed in just four variables.

Write X=(x,z), Y=(y,w) for their low two Witt digits, and replace the second Witt slot by its negative for sign convenience. This is a sign change in each odd-prime Witt coordinate; it preserves the slot caps and the identity/swap conditions. The third sector now reads X=U+V and Y=V in Witt addition. For U=(u,a), V=(v,b), the substitution is
```
x = u+v, y = v, z = a+b+C(u,v), w = b
C(u,v) = -sum_{i=1}^4 (binom(5,i)/5) u^i v^(5-i).
```
For a monomial x^A y^B z^C w^D the first two costs are 2A+5C and 2B+5D. Keep it only if both are at least 25. Expand under the third substitution, then retain only monomials whose cost in u,a is less than 25. The kernel of that residual matrix is the simultaneous subspace, since with only the lowest two digits the leading normal form needs no new coordinate. For unequal caps put the corresponding bounds directly on A+5C and B+5D.

## Results

| Integral weight | 26–38 | 39 | 40 | 41 | 42 | 43 | 44 | 45 | 46 | 47 | 48 | 49 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| No slot cap | 0 | 2 | 5 | 11 | 21 | 34 | 52 | 74 | 96 | 124 | 152 | 183 |
| Cap 26 | 0 | 2 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Cap 25 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

Weights 0–25 and the cap-25 weight-50 piece are zero too. The calculation is homogeneous, so mixing weights cannot evade the cap-25 exclusion. An explicit cap-26 witness is x^13 y^13 (x-y)^13. The second basis direction necessarily uses a second digit: on bottom digits alone the three distinct linear forms each have multiplicity at least 13.

Omitting the carry happens to give the same dimensions for weights 0–49 with no slot cap, but **not the same subspaces**. The weight-41 polynomial x^13 y^13 (x-y)^10 (z-w) passes the fake shear and fails the actual one: the first u-adic term in C is -u v^4, of raw order 2, so the third-sector order is 22 rather than 25. With z-w replaced by z-w-C(x-y,y) the actual order is 25 and the first two tests still hold, since the whole last factor is a polynomial and x^13 y^13 already secures those tests. This gives an explicit comparison on the same marked polynomial, rather than comparing dimensions in separate bases.

## Exact replay

Run the following with Node or a modern JavaScript console. Each row is a sparse polynomial over F5. The keys are packed exponent vectors; their tested total degrees prevent overflowing any component of the base. Reduction uses exact residues, and records one nonzero dependence in the first surviving weight.
```js
const count = (p,s,D,carry=true,cap=D)=>{
 const mod=x=>(x%p+p)%p,B=D+1;
 const enc=(a,b,c,d)=>a+B*(b+B*(c+B*d));
 const dec=n=>[n%B,Math.floor(n/B)%B,Math.floor(n/B**2)%B,Math.floor(n/B**3)];
 const add=(m,k,v)=>{const z=mod((m.get(k)||0)+v);if(z)m.set(k,z);else m.delete(k)};
 const mul=(a,b)=>{const c=new Map();for(const [i,v] of a)for(const[j,w]of b)add(c,i+j,v*w);return c};
 const chans=[new Map([[1,1],[B,1]]),new Map([[B,1]]),new Map([[B**2,1],[B**3,1]]),new Map([[B**3,1]])];
 let bin=1;for(let i=1;i<p;i++){bin=bin*(p+1-i)/i;if(carry)add(chans[2],enc(i,p-i,0,0),-bin/p)}
 const powers=chans.map((c,i)=>{const a=[new Map([[0,1]])];while(a.length<=Math.floor(D/(i<2?1:p)))a.push(mul(a.at(-1),c));return a});
 const tab=[];let witness;
 for(let W=0;W<=D;W++){let n=0;const bank=new Map();
 for(let c=0;c*p<=W;c++)for(let d=0;(c+d)*p<=W;d++)for(let a=0;a<=W-(c+d)*p;a++){const b=W-(c+d)*p-a;
 if(2*a+p*c<s||2*b+p*d<s||a+p*c>cap||b+p*d>cap)continue;
 n++;let row=mul(mul(powers[0][a],powers[1][b]),mul(powers[2][c],powers[3][d]));
 for(const k of row.keys()){const [a,b,c]=dec(k);if(2*a+p*c>=s)row.delete(k)}
 let cert=new Map([[enc(a,b,c,d),1]]);
 while(row.size){const k=Math.min(...row.keys()),v=row.get(k);
 if(!bank.has(k)){bank.set(k,[row,cert]);break;}
 const [old,cs]=bank.get(k);let f=0;while(mod(f*old.get(k)+v)!==0)f++;
 for(const [i,w] of old)add(row,i,f*w);for(const [i,w] of cs)add(cert,i,f*w);
 }
 if(!row.size&&!witness)witness={W,terms:[...cert].map(([k,v])=>[...dec(k),v])}
 } tab.push([W,n,n-bank.size]);}
 return {tab,witness};
};
const plain=count(5,25,49), cap25=count(5,25,50,true,25), cap26=count(5,25,49,true,26);
const active=o=>o.tab.filter(r=>r[2]).map(([w,_,d])=>[w,d]);
const check=(b)=>{if(!b) throw Error("failed")};
check(JSON.stringify(active(plain))===JSON.stringify([2,5,11,21,34,52,74,96,124,152,183].map((d,i)=>[39+i,d])));
check(active(cap25).length===0 && cap25.tab[50][1]===36);
check(JSON.stringify(active(cap26))===JSON.stringify([[39,2],[40,1],[41,1]]));
check(JSON.stringify(active(count(5,25,49,false)))===JSON.stringify(active(plain)));
console.log(plain.witness, active(plain));
```

## Cross-checks in the archive

1. [Marked tournament arcs and first carry](https://github.com/eliottcassidy2000/abstract-structures/blob/bb0ca804baa14d72b5106124f8178897be478633/abstract-concepts/four-arc-witt-carry-adaptive-parity-phase.md): compare the same marked input, not the output count. The polynomial above is the carry-sensitive check for this shear.
2. [Sparse Frobenius overlaps](https://github.com/eliottcassidy2000/abstract-structures/blob/654f1473db86a24aeb11d18181984e7f6ec693c0/abstract-concepts/frobenius-sparse-cycle-alignment-gcd-and-cut-distance.md): overlap counts there suffice only with stable endpoint cycle IDs. Here the exact analogue to test is named coordinates on the first two kernels before the third restriction; replacing the third chart by an equal-rank space fails as just shown.
3. [Rule 90 extreme marks versus integer span](https://github.com/eliottcassidy2000/abstract-structures/blob/bb0ca804baa14d72b5106124f8178897be478633/abstract-concepts/collatz-27-rule-90-overlap-depth-127-extreme-marks.md): unrestricted aggregate spans there hide individual-board obstructions. The slot-cap comparison here tests a different, literal mark: projecting only to total weight does not detect the cap-25 obstruction.
4. [Signed Gilbreath wheel alignment](https://github.com/eliottcassidy2000/math/blob/c4ceb934336936f9da94fd3bb5de56fc460ec5ff/research/heraclitus-gilbreath-signed-overlap-density-order-comparison.md): the shared signed spacing is essential there as well; neither comparison promotes wheel data to actual primes.

This is not a fresh Lean verification, an all-exponents dimension formula, a claim at larger depth, or an absolute-shtuka construction. The next exact test is to combine exponent windows before the residual elimination, and then include the weight-50 repair and degree-25 digits in common named coordinates.
