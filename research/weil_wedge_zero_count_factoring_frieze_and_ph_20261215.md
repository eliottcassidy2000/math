# Exact zero counts in the one-eighth wedge are equivalent to integer factorization

Follow the [signed wedge archive](https://github.com/eliottcassidy2000/math/blob/1e1a2a7f50e16ea3ead380b056ce9931c76841e9/05-knowledge/results/eighth_wedge_xor_octonion_schoenfeld_20261206/replay.js) to the singular target (ab=0). Unlike the nonzero colors, the zero color needs the two axes removed before passing to nonzero residue orbits. An exact count on this unsigned wedge, queried at polynomial-bit even powers, recovers the integer's full factorization deterministically in polynomial oracle time. This is not a fast method for computing the count itself.

## Folded count, including the diagonal correction

For odd (n>1) let (Z(n)) count the pairs (1le ale ble (n-1)/2) with (nmid ab). Write (U(n)=sum_{amod n}gcd(a,n)) and (B(n)=prod_{p^eparallel n}p^{lfloor e/2floor}). Then
[
8Z(n)=U(n)-2n+1+2(B(n)-1).
]
Each row on the full ring has (gcd(a,n)) zero products. The union of the axes contributes (2n-1). Independent signs on nonzero entries are free for odd (n), so first divide by four. Swapping then has ( (B(n)-1)/2) fixed pairs of sign classes: these are the nonzero square-zero residues modulo sign. Averaging the identity and swap proves the formula. For an odd semiprime (pq) with (p
e q), this reduces to (4Z=(p-1)(q-1)), so (p+q=n+1-4Z); one exact count suffices with the semiprime promise.

## Even-power interpolation factors arbitrary inputs

Strip 2 and all prime factors at most (L=lceillog_2 Nceil) by plain trial division; call the remaining odd cofactor (m). If (m=1) stop. For each (t=2,4,ldots,2L), ask for (Z(m^t)). The diagonal correction at (m^t) is known without the factors because (B(m^t)=m^{t/2}). The divisor sum for (U) is multiplicative with (U(p^j)=p^j+j(p-1)p^{j-1}); thus the recovered outputs, divided by (m^t), are the samples of
[
 F(T)=prod_{p^eparallel m}left(1+e(1-1/p)Tight).
]
The constant term (1) and the (L) samples determine (F), whose degree is at most (L). All query moduli have (O(L^2)) bits and all rational interpolation objects have polynomial bit size (use the usual Lagrange formula and common denominators). Factor this *rational polynomial* by the [Lenstra–Lenstra–Lovász algorithm](https://doi.org/10.1007/BF01457454). Normalize each linear factor to constant term 1. Its slope in lowest terms has denominator (p), because (1le ele L<p), and numerator (e(p-1)), giving (e). Conversely, the factorization gives (U,B,Z) directly in polynomial time. The reduction uses exact counts, not a color-existence query or approximate moments.

## Frieze and released comparison: keep the mark

The [odd-frieze archive](https://github.com/eliottcassidy2000/math/blob/c04cde2db2cacb2f7fdb1f173619cb8bce8e4a00/05-knowledge/results/moore57_fermat17_boundary_and_odd_friezes_20261208.md) uses (M(x)=egin{pmatrix}x&-1\\1&0end{pmatrix}) and its trace. The length-two continuant ( (M(a)M(b))_{11}=ab-1) sees the zero test as the marked value (-1) mod (n). The trace reads (ab-2) instead; this is an exact two-step dictionary, not a theorem that every wedge glues into a positive closed frieze. For a fixed row, (ker(	imes a:mathbb Z/n	omathbb Z/n)) locally has length (min(v_p(a),v_p(n))) over (mathbb Z_p), taking (v_p(0)=infty). The size of that same row's kernel is the product of its local sizes; logs give the additive defect (loggcd(a,n)). The wedge forgets the row marks and sums exponential, not logarithmic, weights. Powers and exact interpolation regain the global factor data in this particular one-dimensional family. This tests the distinction between local length and an aggregated report in the [released finite-lattice comparison audit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2ac8bcd3c1f5fc97a900daf2a715b228628d0040/notes/finite-lattice-adelic-degree-and-intersection-obstruction.md). It identifies neither the general comparison object nor an absolute shtuka.

## Complexity boundary

Use the Boolean language (D={(n,b): n	ext{ has a prime divisor at most }b}), for (nge2). A positive certificate supplies the prime; a negative certificate supplies the complete prime multiset, checked by multiplication and [AKS primality](https://annals.math.princeton.edu/2004/160-2/p12), with every factor (>b). Both certificates have polynomial bit length. Binary search on (b), followed by division and repetition, gives full factoring in polynomial time with (D). Conversely the exact counting threshold language for (Z) is also in (NPcap coNP): the full list verifies the count in either case. As the output length is polynomial, the threshold oracle recovers the exact count by binary search. In fact any (Ain NPcap coNP) gives (NP^A=NP): guess a polynomial query/answer transcript and certify both types of answer. Complementation and iteration then give (PH^A=PH) with no assumption of a hierarchy collapse. This is a Boolean comparison, not a transfer from a matrix multiplication exponent or an arithmetic circuit result. No verified identification of the local label MC3 is made here.

## Exact replay

```js
console.log((()=>{
const gcd=(a,b)=>b?gcd(b,a%b):a;
function split(n){const a=[];for(let p=2;p<=n;p++){if(n%p)continue;let e=0;while(n%p===0){n/=p;e++}a.push([p,e]);}return a;}
function C(n){let z=0;for(let a=1;a<n;a++)z+=gcd(a,n);return z+n;}
function direct(n){let z=0;for(let a=1;a<=n/2;a++)for(let b=a;b<=n/2;b++)z+=+(a*b%n===0);return z;}
function formula(n){let U=1,B=1;for(const [p,e] of split(n)){U*=p**e+e*(p-1)*p**(e-1);B*=p**Math.floor(e/2);}
return (U-2*n+1+2*(B-1))/8;}
let a=0,b=0;
for(let n=3;n<=399;n+=2){if(direct(n)!==formula(n))throw Error(n);a++;}
for(let n=3;n<=23;n+=2)for(const t of [2,4]){const k=n**t,F=split(n).reduce((q,[p,e])=>q*p**(t*e-1)*(p+t*e*(p-1)),1);
if(F!==C(k)||8*formula(k)!==F-2*k+1+2*(n**(t/2)-1))throw Error([n,t]);b++;}
return {directCases:a,poweredCases:b};
})());
```
