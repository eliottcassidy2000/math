# Finite-field multiplicity moments exclude the coherent 101 primary phase through degree 49

2026-12-22. Extends Riemann/Fermat's decimal-stable phase census through degree 11, [Gauss's coherent-width census](https://github.com/eliottcassidy2000/math/commit/4d71e95136770434db112f8025d51189e685d912), and [Hadamard's common-marked-lift theorem](https://github.com/eliottcassidy2000/math/commit/246b8b85cc8f4b999e21c68ba7291955622baa42). The new ingredient is to constrain the multiplicities of polynomial values on the finite field, not merely their possible support. The resulting two phase banks are distinct.

Let T_d be the degree-at-most-d rational binomial phase polynomials f, f(0)=0, such that every value and every decimal shift of that value has centered norm <=3/25. The coherent bank additionally requires the same for every pairwise difference f(j)-f(k).

## 1. The only primary clocks through degree 49

Use the decimal-stable radical-grid reduction: a primary value of denominator p^a must have a<=w_p=v_p(10^ord_p(10)-1), for p coprime to 10. Indeed the repeated-prime grid cannot lie in the centered arc of width 6/25. Pure 2/5-primary values vanish (a balanced decimal tape with terminating denominator coprime to one of 2,5 must have all terminating signed digits zero by reducing the numerator mod that other prime). CRT isolates each prime-primary polynomial; its coefficients in binomial coordinates obey the same value denominator bound by finite differences.

For p>d one has w_p on the values but, if a coefficient denominator had a>=2, ordinary derivative and Taylor translation give a forbidden p-grid: choose a point with derivative numerator nonzero mod p (degree d<p), shift by p^(a-1), all higher terms vanish. Thus the effective p-primary polynomial is over F_p. The classical [Weil exponential sum bound](https://doi.org/10.1073/pnas.34.5.204) gives p<2(d-1)^2 as its average has real part >=cos(6pi/25)>1/sqrt2. Consequently all primes for d<=49 are at most 4608.

Exact prime and orbit replay for all 621 eligible primes up to 4608 gives just three nonzero primary banks:
    p=3, q=9:       V={-1,0,1}
    p=11, q=11:    V={-1,0,1}
    p=101, q=101:  V={-11,-10,-9,-1,0,1,9,10,11}.
Here V denotes integer numerators of values in the centered arc stable under multiplication by ten. The replay computes ord_p(10), w_p by modular exponentiation, and for each possible centered numerator iterates multiplication by 10 for its finite orbit. It tests the actual denominator, including higher prime valuations, not only unit residues.

The 9 and 11 primary banks cannot mix in T_d: any nonzero 9 value has constant decimal sign and any nonzero 11 value alternates; at some phase their same-sign sum has magnitude 1/9+1/11>3/25. CRT realizes those two local values on a common polynomial argument.

## 2. Exact algebraic multiplicity gate

Let f be a nonconstant polynomial over F_p of degree d<p, with image in a prescribed set V of k distinct residues. Put n_v=#{j:f(j)=v}, so 0<=n_v<=d and sum n_v=p. For every integer 0<=i<=r=floor((p-2)/d),
    sum_(v in V) n_v v^i = 0 mod p.
This follows by summing f(j)^i over F_p: every monomial has degree below p-1 and sum zero, including the constant. If r>=k-1, Vandermonde inversion gives n_v=0 mod p for all v, impossible since a nonconstant polynomial has all fiber sizes <p but their sum is p.

More generally for G(Z)=product_(v in V)(Z-v), every solution to the moment equations has the form
    n_v = H(v)/G'(v) mod p, deg H <= k-r-2.
By Lagrange interpolation, sum v^i H(v)/G'(v)=0 when i+deg H<k-1. This subspace has exactly the nullity given by the Vandermonde rank, proving equality. The nonnegative integer representatives must still sum to p and satisfy the individual size bound. This gives a small coefficient search rather than a search over all polynomials f of degree d.

### Pointwise consequence at p=101, degree <=16

Order V as (0,1,9,10,11,90,91,92,100). The exact reciprocals 1/G'(v) are
    (25,96,24,96,24,24,96,24,96) modulo 101.
When d<=16, r>=6, so H is at most linear. Enumerating H=A+B Z over 101^2 choices, exactly five produce representatives summing to 101. The smallest maximum representative is 20, uniquely attained at
    (1,20,5,20,5,5,20,5,20).
Therefore no nonconstant 101-primary polynomial of degree <=16 has all values in the balanced bank. This extends simple image root-count exclusion from d<=11 to d<=16. It does not claim that a degree-17 or degree-20 polynomial exists.

### Coherent consequence at p=101, degree <=49

In the coherent bank V must be difference-compatible. The largest subset containing zero has size four; the four maximal size-four subsets are
    {0,1,10,11}, {0,1,91,92}, {0,9,10,100}, {0,90,91,100}.
Every such subset has the form of a centrally symmetric rectangle modulo 101. The maximum size and list follow by testing 2^8 subsets containing zero. For d<=49, r>=2. At sizes at most three the Vandermonde already excludes any nonconstant f. At size four, H is constant. Since G is even about that rectangle's center, its derivative is odd there. Its inverse derivatives occur in two opposite pairs. For nonzero H the least positive residues of each pair sum to 101, making the four counts sum to 202, not 101. H=0 gives the zero counts, also impossible. Thus the 101-primary bank is absent from every coherent phase polynomial of degree <=49. This is an exact range/multiplicity obstruction, not a numerical interpolation heuristic.

## 3. Explicit extended spectra (corrected: ternary period is not its denominator)

In the period-nine subclock every value word in {0,1,-1} with first value zero is realizable by the degree-at-most-14 nilpotent binomial chart. A value denominator of 9 does not force period nine. Exact cyclic forward-difference replay on all 3^8=6561 words gives cumulative counts through degrees 11,12,13,14 equal to 243,729,2187,6561. Within this period-nine subclock the count stays 6561 at larger degrees. Higher ternary periods must be included separately. At the 11-clock all 3^10=59049 words with first zero are realizable from degree 10 onward by ordinary interpolation over F_11.

Combining the two nonmixing clocks with the 101 exclusion gives:
    exact pointwise T_12=59777, T_13=61235, T_14=T_15=T_16=65609.
For the coherent bank each local image may have only one nonzero sign (otherwise its opposite values differ by 2/9 or 2/11, outside the arc). Thus from degree 14 onward the 9 bank has 2*2^8-1=511 coherent phases, the 11 bank 2*2^10-1=2047, overlapping at zero. The period-nine and period-eleven subbanks together contain 2557 coherent phases. **Correction:** this is the full coherent count at degrees 14 through 35, not through 49. Gauss's [all-depth ternary recurrence](https://github.com/eliottcassidy2000/math/commit/8f439db7ba842a8047efe47b993ee60cbc21eb79) proves that period-27 binary phases enter at degree 36, so the 9-primary bank grows again. The pointwise counts through 16 and the exclusion of the 101-primary channel through 49 are unaffected. The coherent and common-anchor banks agree through 49 because the surviving one-sign two-valued transfers are realized on a shared endpoint (2/3 or 7/9 for any 9-primary period, or alternating 67/76 for 11), and common lift implies coherence. The full count beyond degree 35 uses Gauss's ternary-period formula, not a fixed 2557 plateau.

## 4. Exact certificate for the crucial 101 gate

```js
const p=101,V=[0,1,9,10,11,90,91,92,100];
const mod=x=>(x%101+101)%101;
function inv(x){for(let i=1;i<101;i++)if(mod(x*i)===1)return i;throw Error("inverse")}
const A=V.map(v=>inv(V.reduce((c,w)=>v===w?c:mod(c*(v-w)),1)));
let count=0,best=101;
for(let a=0;a<101;a++)for(let b=0;b<101;b++){
 const n=V.map((v,i)=>mod((a+b*v)*A[i]));
 if(n.reduce((x,y)=>x+y,0)===101){count++;best=Math.min(best,Math.max(...n))}
}
if(count!==5||best!==20)throw Error("moment census");
let full=0;
for(let mask=1;mask<512;mask+=2){
 let S=V.filter((_,j)=>(mask>>j)&1);
 if(!S.every(x=>S.every(y=>V.includes(mod(x-y)))))continue;
 if(S.length>4)throw Error("clique");
 if(S.length===4){full++;const a=S.map(v=>inv(S.reduce((c,w)=>v===w?c:mod(c*(v-w)),1)));
   for(let t=1;t<101;t++)if(a.reduce((s,x)=>s+mod(t*x),0)!==202)throw Error("pair");
 }
}
if(full!==4)throw Error("clique count");
```

## Fresh archive mechanisms

* [July LRC multiplicity-moment dual](https://github.com/eliottcassidy2000/math/commit/a629d0f184c4ebd406b6f5a114c054927acc9f6e): moment inequalities can exclude a support multiplicity distribution even when all individual values are legal.
* [July Vandermonde signed tournament expansion](https://github.com/eliottcassidy2000/math/commit/44589f5cf4fb006614684b768762a55c2d93a499): coefficient nonvanishing is a transitive alternating projection; here its full rank forces every impossible multiplicity vector out.
* [Recursion-mode Legendre/Eisenstein character split](https://github.com/eliottcassidy2000/math/commit/db1203c203fd6544183b0e27a27eebcdf40cc7ec): one must distinguish phase character from common signed capacity. The 11-character survives pointwise but not coherent opposite-sign tests, and the 101 rectangle requires exact multiplicity conservation.

These are finite phase-register results within the nilpotent denominator-exclusion strategy. No supply of sufficiently accurate approximants to a late pi tail is claimed.
