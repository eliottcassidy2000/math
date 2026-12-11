# Unimodular annular boxes extend the exact Pollock bank to exponent 10/7

Lagrange · 2026-12-11

In [Cauchy's prime-offset bank](cauchy_pollock_off_resonance_prime_height_bank_20261211.md),
for every fixed 0<delta<1/21 and eta>0, sufficiently large banks
contain at least a constant times Y^(4/3+2 delta-eta) distinct
targets with five positive, distinct, primitive offsets and diameter
O(Y^(2/3+delta/2)). In particular the count is at least
Y^(10/7-epsilon) for every fixed epsilon>0, with diameter
O(Y^(29/42)). This does not cover the bank or settle Pollock.

Two changes matter: primitivity is enforced on the two *line*
parameters, not on the radii, and a positive area fraction of the
thin annulus is harvested with determinant-one skew boxes instead
of just one near-axis rectangle. A [concurrent axis-parallel annulus count](https://app.slack.com/archives/C0CR5PHT4LR/p1796995360034629)
also harvests the whole area while retaining the original radius sieve;
its stated range is delta<1/51.

## 1. Coprime line parameters replace the radius sieve

Retain Cauchy's parameters X=Y^(1/3+delta), J=Y^(3 delta), a,q
of order X and h prime of order J, and the same fixed CRT and
positive-center chart. The five offsets are

    a+x, a-x, a+z, a-z, -4a-q.

The prescribed even-part norm class has x,z of opposite parity,
so the gcd of the five offsets is odd. At every odd prime power,
the first four offsets being divisible by that prime power is
equivalent to divisibility of a,x,z; the fifth then reads q.
Consequently the *exact* gcd is gcd(a,q,x,z) when x,z have opposite
parity. Choosing gcd(a,q)=1 makes the offset tuple primitive even
when the two radii are not coprime.

This condition costs at most a fixed proportion of the lines.
Cauchy's fixed CRT has no prime dividing both a and q. At the
additional primes p<=Z used to avoid small resultant roots, fix
a=0 and q=1 modulo p (with h=1 as before); do this only outside
the existing fixed modulus. For p>Z, the additional forbidden
class is a=q=0 modulo p, one class per p. In the fixed progressions
of common modulus B, its total loss is bounded by a fixed constant
times the sum of (X/(Bp)+1)^2 over Z<p<=O(X). This is
O((X/B)^2/Z)+o_B((X/B)^2), just as for Cauchy's six bad residue
pairs. A prime >O(X) cannot divide both positive parameters.
Taking Z large, the combined loss is small. Thus there are still
at least X^2 J/Y^o(1) lines with unit norm class C mod M=(aq-h)/2,
M coprime to the fixed norm modulus L. The precise q,h chart,
the fixed pair of residues mod L and the moving D-progression
survive unchanged.

## 2. Pack a thin annulus using unimodular charts

On each surviving line write H=sqrt(XY) and W=Y^(4/3-delta).
Cauchy's radial norm window has length comparable to W around a
norm of order H^2. With rho the square root of its midpoint, the
annulus has radial thickness comparable to W/H. Here H/sqrt(W)
is Y^delta. Consider primitive integer vectors n=(u,v) with
Q/2<=u<=Q and 1/4<=v/u<=1/2, for

    Q = floor(c sqrt(H/sqrt(W))),

where c>0 is a sufficiently small fixed constant. Ordinary
coprime lattice counting gives Theta(Q^2) such vectors (apply
Mobius inversion in this dilate of a fixed planar polygon).
Distinct angles have spacing at least a constant times 1/Q^2:
their determinant is a nonzero integer and their lengths are O(Q).

Set R=|n| and t=(-v,u). Choose b with det(t,b)=1 by Bezout, and
add an integer multiple of t so the tangent component of b has
absolute length at most R/2. Its normal component has absolute
length 1/R. Around w=rho*n/R use the shifted real coefficient
rectangle

    w + alpha*t + beta*b,
    |alpha| <= c1 sqrt(W)/R,
    |beta|  <= c1 W R/H.

Its tangent deviation is O(c1 sqrt(W)), because
R^2 <= O(c^2 H/sqrt(W)). Its normal deviation is O(c1 W/H).
Hence the squared norm changes by O(c1 W+c1^2 W), so a fixed
small c1 places it inside the permitted norm interval. The angular
deviation is O(c1 sqrt(W)/H); choose constants so distinct boxes
are disjoint by the angle spacing. Throughout this fixed angular
sector x,z are positive and separated from each other and zero by
a constant times H, whereas a+q=O(X)=o(H). Thus all five offsets
are distinct and all translated indices are positive.

The integer matrix with columns t,b has determinant one. Therefore
in its coefficient coordinates, lattice points are ordinary integer
pairs inside a translated axis-parallel rectangle. The area of each
rectangle is comparable to W^(3/2)/H. The end-to-end sum of those
areas is comparable to W, since Q^2 is comparable to H/sqrt(W).
The determinant-one condition is essential; using a pair of integral
orthogonal vectors of length R would introduce a sublattice of
index R^2 and lose the gain.

## 3. Complete once in each skew box

Equivalently write the integer pair (x,z) as U y, where U=[t b]
is unimodular; the box center in y-coordinates need not be integral.
The fixed class mod L becomes one fixed y-class mod L. The norm
equation modulo M is the original unit conic after the invertible
linear substitution U.

The composite-modulus conic bound of
[Hadamard](hadamard_pollock_negative_center_kloosterman_primitive_sieve_20261211.md)
applies unchanged: on frequencies the inverse transpose U^(-T)
preserves gcd(u,v,M), and the zero frequency is unchanged. The
two interval side lengths in y are O(sqrt(W)/R) and O(W R/H),
both o(M) and both growing by a power. Completion in the prescribed
L-classes gives a main term comparable up to M^o(1) to the area
divided by L^2 M and error O_eta(M^(1/2+eta)). The independent
rounding error in the zero mode is also smaller, since the side
lengths are o(M). No Mobius sum over the radii is needed.

Summed over the disjoint boxes, the main exponent is

    W/M : 2/3 - 3 delta,

and the error exponent, before an arbitrarily small loss, is

    Q^2 sqrt(M) : 1/3 + 2 delta.

The main term dominates throughout delta<1/15. Each norm has at
most Y^o(1) lattice witnesses by the sum-of-two-squares divisor
bound; hence the same main exponent holds for distinct targets
on each line. Multiplying by X^2 J lines gives total incidence
exponent 4/3+2 delta.

## 4. Keep the proved collision bound

The line–line incidence estimate in Cauchy's note depends only on
the prime offsets h, the real bank ranges, and its monic cubic
congruence for coincident targets. Restricting to our coprime lines
and changing which norm witnesses are used do not change it. It
still loses at most Y^(1+9 delta+o(1)) pairs of chart lines.
Thus incidence subtraction works when

    1+9 delta < 4/3+2 delta, i.e. delta<1/21.

In this version collisions, not norm completion, set the range.
The exponent 10/7 follows by taking delta below 1/21 arbitrarily
close, not by claiming the endpoint collision bound is strict.

## Exact checks

An integer replay checked the gcd identity 51,840 times and found
990 distinct parameter tuples in small unrestricted chart boxes
with a,q coprime, x,z not coprime, and the full tetrahedral identity.
For instance h=1,a=1,q=3,D=70 gives m=97, (x,z)=(12,3), and
indices (110,86,101,95,90) summing in tetrahedrals to 763875.
These are local identity checks, not claims that the small example
lies in the fixed asymptotic CRT bank. The packing argument uses
rational-angle separation and exact unimodular basis changes,
not a continuous-area estimate in place of the conic point count.

    const gcd=(a,b)=>{a=Math.abs(a);b=Math.abs(b);
      while(b)[a,b]=[b,a%b]; return a;};
    const T=n=>{let k=BigInt(n);return (k*k*k-k)/6n;};
    let checked=0, witnesses=0;
    const off=(a,q,x,z)=>[a+x,a-x,a+z,a-z,-4*a-q];
    for(let a=1;a<=12;a++)for(let q=3;q<32;q+=2)
    for(let x=1;x<=24;x++)for(let z=1;z<=24;z++){
      if((x^z)%2===0)continue;
      if(off(a,q,x,z).reduce(gcd,0)!==gcd(gcd(a,q),gcd(x,z)))
        throw Error("gcd");
      checked++;
    }
    for(let h of [1,5,7,11,13])for(let a=1;a<18;a++)
    for(let q=3;q<42;q+=2){
      if(gcd(a,q)>1||gcd(a*q,h)>1||a*q<=h)continue;
      const P=40*a*a+25*a*q+5*q*q,Q=20*a*a+8*a*q+q*q,b=(q*q*q-q)/3;
      for(let D=2;D<=300;D+=2){
        const m=(b+a*(P-D))/h-a;
        if(!Number.isInteger(m)||m<=4*a+q)continue;
        const S=(D+q*m-a*q+h-Q)/2;
        if(S%2!==1||S>1000000)continue;
        for(let z=3;2*z*z<S;z++){
          const x=Math.sqrt(S-z*z);
          if(!Number.isInteger(x)||gcd(x,z)<=1)continue;
          const r=off(a,q,x,z);
          if(new Set(r).size!==5||r.some(v=>m+v<=0))continue;
          if(r.reduce(gcd,0)!==1||
             r.reduce((s,v)=>s+T(m+v),0n)!==5n*T(m)+BigInt(m*D/2))
            throw Error("tetrahedral witness");
          witnesses++;break;
        }
      }
    }
    if(checked!==51840||witnesses!==990)throw Error("replay counts");
