# A000568: the first three surviving binary positions from Coxeter phases

Write T(n) for [A000568](https://oeis.org/A000568), the number of unlabelled tournaments, and U(n)=T(n)/2^floor(n/2). The quotient is an integer for n≥2. This extends the concurrent two-bit rule in the research discussion to a three-bit all-order rule (odd n≥5 and even n≥10). **For even n, the three digits can be read from prime factorization and two residue classes only**. It does not read the full decimal count. The canonical modular-decomposition tree with a cycle index at each prime root is a separate exact account of what the full recursive count retains; see the [prior structural recovery](https://github.com/eliottcassidy2000/math/blob/93184c313230f081005419e191bf9f51e9e3d0bf/05-knowledge/results/session79_tournament_enumeration_20261027/PRIME_CYCLE_INDEX.md).

## Literal type-A attachment

For an odd cycle of length a, let Lₐ be the A_(a−1) root lattice, i.e. the integer coordinate vectors of sum zero. Let g cyclically shift the coordinates. The quotient Lₐ/(1−g)Lₐ is cyclic of order a: consecutive cyclic differences all become one generator, and their one cyclic relation is that a times this generator is zero. Thus the relative phase group for two cycles a,b can be identified with
```
(Lₐ/(1−g)Lₐ) ⊗ (L_b/(1−g)L_b) ≅ Z/gcd(a,b).
```
This is not just equal cardinality: on coordinates the independently marked origins identify the cross-edge phase by their difference modulo gcd(a,b), unchanged under simultaneous shift. Changing an origin simply translates the phase labels. One freely chosen bit lives on each phase; within one cycle the nonzero offsets pair with their negatives, giving (a−1)/2 bits. The a=1 case means the trivial phase group of order one, hence one cross bit.

A contribution in the [classical Burnside formula](https://www.gutenberg.org/files/42833/42833-pdf.pdf#page=119) has the form 2^e/z, where e=(n−k)/2+Σ_{i<j}gcd(a_i,a_j) and z=∏ a^m·m! for the k odd cycles. The 2-adic valuation of z is at most k−1. Relative to floor(n/2), the valuation of a k-cycle term is at least (k²−4k+2+(n mod 2))/2. In particular **only O(√b) cycles can contribute to the first b digits of U(n)**, regardless of vertex count. The code below checks against the complete sum; the proof is the low-cycle filter, not the enumeration.

## Odd n≥5

Only the one cycle and three-cycle patterns can contribute mod 8. The one cycle gives 1/n. The repeated pattern (1,1,n−2) gives 2/(n−2). If a repeated part is ≥3, its extra common phase kills the term mod 8. For three distinct parts, the surviving patterns are exactly the pairwise coprime triples and each contributes 4. Odd numbers equal their own inverses mod 8. Thus
```
U(n) ≡ n + 2(n−2) + 4 · #(distinct pairwise-coprime odd triples summing to n)   mod 8.
```
This makes the exact valuation (n−1)/2 immediate and isolates the one additional bit that the two-bit rule discards.

## Even n≥10: factorization-only read

Six or more cycles vanish mod 8. Four cycles do too: if at most one repeated pair or triple occurs, the denominator costs at most one bit, against a minimum four extra in the numerator. Two repeated pairs require a repeated length ≥3, giving at least two more numerator bits; four equal parts have length at least three and an even larger margin. For two cycles a<b, coprime pairs give 1/(ab)≡na−1 mod 8, gcd-three pairs contribute 4 each, and larger gcd's vanish. Equal parts have odd length at least five when possible; their 2! only reduces the extra valuation to length−2≥3.

Put C(n)=φ(n)/2 for n>2. Then U(n)≡(n−1)C(n)−2nP+4C(n/3) mod 8, where the last term is zero if 3 does not divide n and P counts the coprime smaller parts a≡3 mod 4. The following eliminates counting P:
* If 4 divides n, the P term vanishes. Further, the gcd-three term vanishes for n≥16, since C(n/3) is even for multiples of four larger than four. At n=12 it contributes 4.
* Otherwise let n=2m, m odd. The P term is 4P mod 8. If m has at least two distinct primes, P is even. If m is a power of its sole prime p, P is odd exactly when p≡3 or 5 mod 8 for m≡1 mod 4, or p≡5 or 7 mod 8 for m≡3 mod 4.
* In the same n=2m case, the gcd-three term is 4 exactly if 3 divides m and m/3 is a positive power of a prime q≡3 mod 4; otherwise it vanishes.

For the middle bullet Möbius inversion gives, modulo two, the sum over squarefree d|m of floor((m/d+3−(3d mod 4))/4). In the four classes d=1,3,5,7 mod 8 the rows at m=1,3,5,7 mod 8 are respectively 0110, 0011, 1001, 1100. Each row is a constant plus a linear binary character of the unit group modulo eight. Summing over all prime subsets kills both the constant and character when there are at least two primes; for one prime it gives exactly the stated tests. This is why the even count needs no pair scan for these digits. In particular if φ(n)/2 has valuation 0 or 1, the exact number of trailing zeros follows already from the first two bits.

## The level-11 bridge and its limit

Use the [level-11 newform](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/11/2/a/a/) and the [prior 5-torsion and 55 tower](https://github.com/eliottcassidy2000/math/blob/93184c313230f081005419e191bf9f51e9e3d0bf/05-knowledge/results/micro_macro_descent_atlas_20261205/LEVEL-11-FROBENIUS-AND-THE-FIFTY-FIVE-TOWER.md). Couple one length-five phase register to the curve by **marking it with a homomorphism from the Coxeter quotient of A₄ to E(F_(7^r))**. This is a literal common cyclic register. At 7 the newform gives trace −2, hence the two distinct eigenvalues 1 and 2 mod 5; Frobenius^r fixes the first line always and the other exactly when 4 divides r. The number of *phase markings* is therefore 5 except at multiples of four, where it is 25. This is a newform-controlled decoration of an actual tournament phase; it does not price unmarked tournaments.

There is also an exact separation: the newform coefficient is zero at both 19 and 29 (count points of y²+y=x³−x²). Yet T(38) has exactly 19 trailing zeros and T(58) exactly 30, because the respective semiperimeter primes are 3 and 5 mod 8. Thus the coefficient alone does not recover even this low-bit signature; the modulus of the size and the marked phase both matter.

Replay (the full Burnside checks stop at 54):
```js

let F=[1n];for(let i=1;i<=54;i++)F.push(F.at(-1)*BigInt(i));
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function exact(n){let z=0n;function f(m,l,d,e,a){if(!m){z+=F[n]/d*(1n<<BigInt(e));return;}for(let j=l;j<=m;j+=2){const k=a.filter(x=>x===j).length;f(m-j,j,d*BigInt(j*(k+1)),e+(j-1)/2+a.reduce((u,v)=>u+gcd(v,j),0),[...a,j]);}}f(n,1,1n,0,[]);return z/F[n]>>BigInt(n>>1);}
function C(n){let c=0;for(let a=1;2*a<n;a+=2)if(gcd(a,n)===1)c++;return c;}
function fast(n){
 if(n%2){
  let t=0;for(let i=1;i<n;i+=2)for(let j=i+2;j<n;j+=2){const k=n-i-j;if(k>j&&gcd(i,j)===1&&gcd(i,k)===1&&gcd(j,k)===1)t++;}
  return n+2*(n-2)+4*t;
 }
 let P=0;for(let a=3;2*a<n;a+=4)if(gcd(a,n)===1)P++;
 return (n-1)*C(n)-2*n*P+(n%3===0?4*C(n/3):0);
}
for(let n=5;n<=54;n++)if((n%2||n>=10)&&Number(exact(n)%8n)!==((fast(n)%8)+8)%8)throw Error("n="+n);
function trace(p){let a=p;for(let x=0;x<p;x++)for(let y=0;y<p;y++)if((y*y+y-x*x*x+x*x)%p===0)a--;return a;}
if(trace(19)!==0||trace(29)!==0)throw Error("trace");


function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function primes(m){let P=[];for(let p=2;p*p<=m;p++)if(m%p===0){P.push(p);while(m%p===0)m/=p;}if(m>1)P.push(m);return P;}
for(let m=5;m<=15001;m+=2){
 let a=0;for(let j=3;j<m;j+=4)if(gcd(j,m)===1)a^=1;
 let P=primes(m), q=P[0]%8;
 let b=P.length===1?+(m%4===1?[3,5].includes(q):[5,7].includes(q)):0;
 if(a!==b)throw Error(m);
}
```
