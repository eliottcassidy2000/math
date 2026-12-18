# Optimal prime-tuple weights for the shared Gilbreath probe

The [relative-spacing analysis](https://github.com/eliottcassidy2000/math/blob/387a37f9bb93c6764b15b6e17c08c410c1814349/research/gilbreath-hard-pair-probe-lifetime-and-relative-shift.md)
decides which translated pairs pass every prime wheel. The same data
can distinguish admissible spacings by their prime-tuple singular
series. The maximum up to spacing X grows as
**a positive constant times (log log X)^15**. This is a weight in the
prime-tuples model, not a count or existence assertion about primes.

## General two-packet formula

Let A,B be nonempty finite integer sets, each individually admissible.
Restrict positive delta to a fixed lower cutoff making A and delta+B
disjoint, and let K=|A|+|B|. Put

    m = max_h |A intersect (h+B)|,
    rho_p = min_delta |(A union (delta+B)) mod p|,
    C = exp(gamma*m) product_p (1-rho_p/p)/(1-1/p)^(K-m).

Here gamma is Euler's constant, and the local minimum is over one
residue period. Then

    max_(delta<=X) S(A union (delta+B)) ~ C*(log log X)^m,

where S(H)=product_p (1-|H mod p|/p)/(1-1/p)^|H|.
Include inadmissible spacings with weight zero. Each rho_p<p:
choose an individually legal translation for A and one for B and take
their difference. For all sufficiently large primes p, the packets
have no internal congruences, and distinct members of the finite
difference set D={a-b} never agree mod p. Thus delta can align at
most one difference class, and rho_p=K-m. This also proves absolute
convergence of the displayed constant and its positivity.

For an upper bound set y=log X. Up to y, independently maximize
each local factor. For p>y, away from primes dividing
product_(h in D)|delta-h|, there are no cross-congruences, so the
tail is 1+o(1). The exceptional primes are at most
O(log X/log y) in number, uniformly in the disjoint spacings,
since each divides a nonzero product of fixed-degree size
O(X^|D|). Each changes the logarithm of the local factor by O(1/p),
so they change the tail by at most exp(O(log X/(y log y)))=1+o(1).
Mertens' product theorem gives the stated upper constant.

For a lower bound take y=(log X)/2 and impose a locally maximizing
delta separately at each prime <=y. The Chinese remainder theorem
gives a solution in [P_y,2P_y), P_y=product_(p<=y)p, still <=X
for large X by the prime number theorem. It is disjoint and
automatically admissible beyond y. The same uniform tail estimate
and log y~log log X attain the same constant. No prime-tuples
hypothesis is needed to maximize the weight; interpreting that
weight as a main term for actual translates is a different claim.

## The concrete shared ninth-output separator

Take the two 16-site patterns obtained by appending
(3,2,3,6,1,6,3,2,3) to the two old half-gap words.

    A = [0,2,6,8,12,18,20,26,30,36,48,50,62,68,72,78]
    B = [0,6,10,12,16,22,24,30,34,40,52,54,66,72,76,82]

The 15 noninitial sites of B are exactly the 15 noninitial sites
of A shifted by 4. Thus h=-4 gives overlap 15; overlap 16 is
impossible because the two spans differ. The difference census
also shows this is the unique 15-fold alignment. It is unusable
as an actual nearby disjoint spacing, but its residues may be
copied at arbitrarily many large primes while keeping the actual
windows far apart.

There are 76 distinct cross differences, all in [-82,78].
For p>160 the local minimum is 17. At smaller primes the
exceptional minima are

    p:      2  3  5  7  11 13 17 19 23 29 31 41
    rho_p:  1  2  4  6   9 12 14 13 15 16 15 16

All other primes have rho_p=17. The prime 41 cannot obstruct
admissibility (there are only 32 sites), but still contributes
to the sharp weight constant.

~~~js
const A=[0,2,6,8,12,18,20,26,30,36,48,50,62,68,72,78];
const B=[0,6,10,12,16,22,24,30,34,40,52,54,66,72,76,82];
const D=new Map();
for(const a of A)for(const b of B)D.set(a-b,(D.get(a-b)??0)+1);
if(D.size!==76||[...D].filter(([h,m])=>m>=15).join()!=="-4,15")
 throw Error("overlap");
const out=[];
for(let p=2;p<=160;p++){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(i=>p%i===0))continue;
 const v=Math.min(...Array.from({length:p},(_,d)=>new Set(
  A.map(x=>x%p).concat(B.map(x=>(x+d)%p))).size));
 if(v<17)out.push([p,v]);
}
if(out.flat().join()!=="2,1,3,2,5,4,7,6,11,9,13,12,17,14,19,13,23,15,29,16,31,15,41,16")
 throw Error("local minima");
~~~

Compared with the smallest admissible spacing, this is a different
optimization: a spacing can pass the same feasibility test and
still carry a growing singular-series advantage. It gives no
unconditional consecutive-prime realization or Gilbreath proof.
