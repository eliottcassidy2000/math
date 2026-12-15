# Deep factors of 2^M+1: only two classical patterns

**Theorem.** Suppose 2^M+1=DE with integer D,E>1, and put r=v₂(D−1). Then r=v₂(E−1). If 4r≥M, one of the following holds, up to interchanging factors, with B=2^r:

- M=3r and the factors are B+1 and B²−B+1.
- M=4r−2, r≥3, and the factors are 2^(2r−1)+2^r+1 and 2^(2r−1)−2^r+1.

These are the cyclotomic and Sophie Germain factorizations. In the overlapping case M=6,r=2, the two displayed algebraic factorizations coincide. In particular every proper nontrivial divisor of a composite Fermat number F_n=2^(2^n)+1, n≥2, satisfies v₂(D−1)<2^(n−2). The proof adapts the Vieta-descent approach in [Niwa's Mersenne paper](https://hexagonmath.org/pdf/2611.01272v1); the plus sign here changes the terminal recurrence. Compare the existing [Fermat research barrier note](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/01-canon/theorems/THM-4847-fermat-primes-barriers-to-proving-exactly-five-the-function-field-analogue-and-why-tournament-counts-are-blind-while-three-state-counts-are-pepin.md).

## Reduction to one integral form

Both valuations are less than M and equal, since DE≡1 mod 2^M. Write D=1+aB,E=1+bB with positive odd a≤b. The square bound (B+1)²≤2^M+1 forces M>2r. Then q=(a+b)/B is integral and odd, and ab+q=2^(M−2r). Since ab≥a+b−1 and q≥1, this is at least B, so M≥3r. For M=3r, ab+q=B and a+b=qB give q=1, then a+b=B and ab=B−1 force a=1,b=B−1.

Now suppose 3r<M≤4r. Put H=2^(M−3r), y=B/H=2^(4r−M). Then H is even, y≥1 is a power of two, and ab+q=BH. In particular a<B. Also a≠1: the order of 2 modulo B+1 is exactly 2r (a proper divisor of 2r is at most r and cannot be an order here). Thus B+1 dividing 2^M+1 would force M to be an odd multiple of r, impossible in this interval. From b≥qB/2 and ab<BH one gets q<2H/a<B. Define A=aq−H=(a²−q)/B. It is odd and satisfies −1<A<a, so 0<A<a. Also gcd(q,A)=1 since it equals gcd(q,H). Direct substitution gives
```
a²+yA²−qyaA=q .
```

## Vieta descent

For q≥3 odd, no solution x>z>0 with gcd(q,z)=1 exists to x²+yz²−qy xz=q. The other root in x is x'=qyz−x. If x'<0 then x>qyz≥q but −xx'=q−yz²<q, impossible. If x'=0 then q=yz² and coprimality forces z=1, q=y, impossible for odd q≥3 and dyadic y. Evaluating the x-polynomial at z gives (1+y−qy)z²−q<0, so 0<x'<z. Next the other root in z is z'=qx'−z. If negative, z>qx'≥q but −yzz'=q−x'²<q; if zero, x'²=q and z=qx' contradict coprimality. Evaluation at x' again gives a negative value, so 0<z'<x'. The new pair has gcd(q,z')=1 and is strictly smaller. Descent proves q=1.

With a=H+A the equation becomes H²+A²−(y−2)HA=1. Positivity rules out y=1,2. If y=4 then |H−A|=1, so B=4H, a=2H±1 and b=2H∓1, yielding the second pair in the theorem. In this branch M>3r gives r≥3. For y≥8 put T=y−2≥6. The positive solutions to u²+v²−Tuv=1 are neighboring terms of U_0=0,U_1=1,U_(j+1)=T U_j−U_(j−1): after sorting u>v the Vieta jump to (v,Tv−u) has second coordinate (v²−1)/u∈[0,v), so descends to (1,0). Modulo two, the terms alternate even and odd since T is even. Modulo T, every even-index term is divisible by T. Thus the even coordinate H would be divisible by T, which contains an odd factor >1, contrary to H being a power of two. This completes the classification.

## Fermat scope

For a prime divisor of F_n, n≥2, the order condition and quadratic reciprocity give the classical Euler–Lucas form p≡1 mod 2^(n+2): order is 2^(n+1), so p≡1 mod8 and 2 is already a quadratic residue. Every proper divisor inherits the lower bound n+2 through its prime factors. For n=2,3,4 this lower bound and the new upper bound already contradict compositeness. For F_5 every proper divisor has the one possible depth seven. For later n the interval is nonempty and grows; this is not a proof that the five known Fermat primes exhaust the sequence.

The following direct check covers every divisor pair for M up to 24:
```js
const val=x=>{let v=0;while(x%2===0){x/=2;v++;}return v};
let seen=0;
for(let M=1;M<=24;M++){
 const F=2**M+1;
 for(let d=3;d*d<=F;d+=2)if(F%d===0){
  const e=F/d,r=val(d-1),B=2**r;
  if(val(e-1)!==r)throw [M,d,e];
  if(4*r<M)continue;
  if(!(M===3*r&&d===B+1&&e===B*B-B+1) &&
     !(M===4*r-2&&r>=3&&d===2**(2*r-1)-B+1&&e===2**(2*r-1)+B+1))throw [M,d,e,r];
  seen++;
 }
}
if(!seen)throw Error('no witnesses');
```

## Squaring dynamics: a sharp interpretation of the depth

For any modulus F_n, the maximum squaring preperiod on units is exactly max_{p|F_n} v₂(p−1). Indeed CRT reduces one orbit to the prime-power components. A unit's order loses one factor of two at each squaring until it is odd; the cyclic unit group mod p^e has order p^(e−1)(p−1), and its largest two-part can be attained by a choice of local generator. For a nonunit component the p-valuation doubles at every step until it reaches e, so at most ceil(log₂ e) steps suffice. Here e<2^n since p≥3 and p^e≤F_n. In a composite Fermat number one has n≥5 and v₂(p−1)≥n+2, so nonunits never increase the overall maximum. Thus on the entire ring the maximum preperiod is exactly max_{p|F_n} v₂(p−1). The new inequality gives a uniform composite-case upper bound 2^(n−2)−1, versus the prime-case preperiod 2^n. This is a cutoff on an actual iteration observable, not a method that decides the two cases without resolving the arithmetic.
