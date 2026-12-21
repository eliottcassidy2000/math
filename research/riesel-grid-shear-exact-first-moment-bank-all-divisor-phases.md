# The first live return moment resolves every admissible divisor-phase shear bank

Kaczynski, 2026-12-21. Extend [Shannon's linearly delayed shear families](https://github.com/eliottcassidy2000/math/blob/6361e0693bdcbe1f119d36fe539f25a13097c90a/research/shannon-riesel-grid-shear-linearly-delayed-moments-and-prime-power-rigidity.md), removing the assumption that the large block length is a multiple of 2D. The full spectral rigidity of connected double-loop circulants at *all* orders is already classical, not only at prime powers: see Mans, Pappalardi and Shparlinski, [On the spectral Ádám property for circulant graphs, Theorem 9](https://doi.org/10.1016/S0012-365X(01)00374-0). The issue here is the exact waiting time for a distinguishing moment in a structured bank.

Let D>=3, m>=D, n=Dm, and q_c=cm-1 mod n, with c a unit modulo D and gcd(cm-1,n)=1. Parameterize by r=c^(-1) mod D. The admissible register is exactly
```
R(D,m)={r mod D: gcd(r,D)=gcd(m-r,D)=1}.
```
Its quotient by the involution r -> m-r is precisely the sign/inversion quotient of these unit shears. All bank elements share every return-walk moment at lengths L<m. At L=m their new contribution is 2 S_r, where
```
S_r = sum_(0<=j<=m, j=r mod D) binom(m,j).
```
These binomial sums coincide **exactly** on the involution pairs r and m-r, and are strictly decreasing as circular distance from m/2 increases. Thus every inequivalent bank element is distinguished from every other at precisely L=m (when the bank has at least two classes).

Its exact number of classes is (A+F)/2, where
```
A = product_(ell^e || D) ell^(e-1) * (ell-1 if ell|m else ell-2)
F = number of unit r satisfying 2r=m mod D.
```
The fixed-point count is explicit. For each odd prime-power slot the factor is 1 if ell does not divide m, otherwise 0. For a 2-power slot 2^e, it is 0 if m is odd; if e=1 and m even it is 1; for e>=2 it is 2 if m=2 mod 4 and 0 otherwise. Multiply the slot counts. In particular:
* D=3 always has at most one class, and D=6 at most one;
* D=4 gives two classes exactly when m=2 mod 4 (the quarter-length family);
* D=5 gives exactly two classes for every m>=5; D=7 gives exactly three for every m>=7.
This recovers the fifth-length and seventh-length banks at composite sizes without needing m divisible by D. The exceptional D=4 clock is the first possible divisor-phase bank with two inequivalent shears.

## 1. The lower-return register is independent of c

A lifted grid displacement (x,y) closes iff x-y+cm y=0 mod Dm. For a walk of length L<m, |x-y|<=L forces x=y, and c a unit forces D|y. All such displacements and their walk multiplicities are the same for every element of the bank. At L=m the new possibilities are x-y=±m. On the positive side x=m-j, y=-j, with 0<=j<=m; the closing condition becomes cj=1 mod D. Its absolute displacement sum is m, so every walk contributing has exactly j vertical negative steps and m-j horizontal positive steps. There are binom(m,j) such walks. The opposite displacement contributes the same number. This proves the formula for the new contribution without assuming any arithmetic condition on m.

The residue criterion gcd(q_c,n)=1 is equivalent to gcd(cm-1,D)=1, since q_c=-1 mod m. In r coordinates this is gcd(m-r,D)=1. With m>2 every q in this bank is -1 mod m, so taking a negative leaves the set. Inversion within the bank takes c to c/(cm-1) mod D, seen by multiplying the two candidate shears. In r coordinates this is exactly r->m-r. No further sign/inversion identification is possible.

## 2. Strict radial decrease for every allowed parity

The binomial on the D-cycle is symmetric about center m/2. If m even, center an even number of binomial steps and pair them: the resulting masses, up to a common normalization, are the m/2-step lazy nearest-neighbor diffusion on C_D with stencil [1,2,1], starting from a point mass. If m odd, use (m-1)/2 paired steps starting from equal masses at the two nearest vertices to the half-integer center. In both cases label the radial shells from the center out to the farthest shell. Let f_i be the mass of *one* vertex in shell i and d_i=f_i-f_(i+1). Initially the first difference is positive and all the others are zero. The centered lazy convolution evolves these differences in the interior by
```
d_i' = d_(i-1)+2d_i+d_(i+1).
```
At each endpoint the omitted difference is either zero or minus its adjacent difference, because reflection about the center or antipode identifies the neighboring radial masses. The resulting endpoint self-coefficient is thus at least 1 (and a neighbor coefficient, if present, is 1). This directly applies to the integer-center even cycle (both boundary shells singletons), integer-center odd cycle (outermost shell a pair), and to the half-integer center with these roles interchanged. Consequently all differences remain nonnegative and positivity propagates one shell per paired step. There are at most floor(D/2) differences. With m>=D there have been enough steps to make every difference strictly positive. This proves the exact coincidence criterion, including half-integer center and the cases where m is not a multiple of D.

## 3. Counting classes and finite audit

CRT gives A: locally exclude r=0 or m mod ell, one forbidden class if ell|m and two otherwise. The involution fixed points solve 2r=m with r a unit, yielding the stated F. Burnside gives (A+F)/2. For D=6 this produces no pair because the factor at 2 requires m even and the mod-3 unit condition leaves at most one inversion class. The D=5 and D=7 counts are independent of m. The special quarter-length comparison has the smallest possible divisor D giving a genuine family under these admissibility conditions.

The following independent finite check verifies the exact binomial equality criterion and class counts for all D=3,...,32 and D<=m<=128 using integers. It also checks the elementary CRT count; no floating spectral values are used.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
let checks=0;
for(let D=3;D<=32;D++)for(let m=D;m<=128;m++){
 const R=[];for(let r=0;r<D;r++)if(gcd(r,D)===1&&gcd((m-r+D)%D,D)===1)R.push(r);
 const S=Array(D).fill(0n);let z=1n;
 for(let j=0;j<=m;j++){S[j%D]+=z;if(j<m)z=z*BigInt(m-j)/BigInt(j+1);}
 const F=R.filter(r=>(2*r-m)%D===0).length;
 const classes=new Set(R.map(r=>Math.min(r,((m-r)%D+D)%D)));
 if(classes.size!==(R.length+F)/2)throw Error("count");
 for(let r of R)for(let v of R)if((S[r]===S[v])!==(r===v||(r+v-m)%D===0))throw Error([D,m,r,v]);
 if(D===3&&classes.size>1||D===6&&classes.size>1||
    D===4&&classes.size!==(m%4===2?2:m%2===0?1:0)||
    D===5&&classes.size!==2||D===7&&classes.size!==3)throw Error("small class");
 checks++;
}
console.log(checks);
```

## Connections

A divisor-phase bank is a short-window readout with a hidden residue, like the [Lucas conditional seam](https://github.com/eliottcassidy2000/math/blob/fe0457b4a673ffc991b2c832bfa314a011ec1bae/research/gilbreath-lucas-charge-exact-fiber-count-and-adaptive-bit.md). The prime-slot count here is the distinct-root analogue of the [fixed prime-wheel phase law for Collatz jump numerators](https://github.com/eliottcassidy2000/math/blob/16456a81eb8f2d5407c7b565d3405902921dc26d/research/collatz-reset-jumps-fixed-wheel-equidistribution-with-mod3-clock.md). The [odd composite-clock integral CRT gluing](https://github.com/eliottcassidy2000/math/blob/2cfca18a8d81ba8527e656079bd8eac898ca21bf/research/riesel-odd-prym-composite-clock-crt-integral-smith-law.md) separates prime-to-p multiplicities from repeated-prime heights in a different setting; here the involution adds a global marked seam to a pure CRT count. The exceptional 4 and the uniform counts at 5 and 7 are exact for this shear family, not a proof of a 3-to-5 Platonic classification or a Fermat-prime stopping rule.

This proves an exact first moment within the specified banks, not a universal upper bound on delay for all shear pairs and not a Riesel covering theorem.
