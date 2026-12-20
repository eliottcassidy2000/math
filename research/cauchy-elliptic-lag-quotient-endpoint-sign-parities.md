# Endpoint products read the parity of the three rational lag-octet sign rows

[Gauss's hypergeometric formula](https://github.com/eliottcassidy2000/math/commit/af393079f83bc556c8bd330037a8509846fa87c4) gives both endpoint values of the monic generic lag quotient Q. The [discriminant](https://github.com/eliottcassidy2000/math/commit/26a9dc591d8ba9b7212f6a4f31def270a6346a46) reads the parity of quadratic *quotient* factors. The endpoints give two different bits: together they determine the parity of each of the three admissible sign rows **among rational generic quotient roots**, without factoring or counting the named lifts.

For p>3, p=8m+r, use Gauss's gamma=(3,1,7,5)/8 for r=(1,3,5,7). Write

    A = chi((gamma)_m / m!),
    C = chi((-1)^m (1−gamma)_m / m!).

The following table gives signs encoding counts (−1 means odd):

    rational sign row (chi(B+8),chi(B−8))    (-1)^(row size)
                     (−,−)                          A
                     (+,−)                          A C
                     (+,+)                          (-1)^m C

The row (−,+) is forbidden by the [named octet Frobenius calculation](https://github.com/eliottcassidy2000/math/commit/1585ba7be27b57316d2e1daa2725456d885f09c1).

## Why quadratic quotient factors contribute no hidden sign

For a named lift h put t=h−1/h, so B=t²+16/t². For generic fibers t is nonzero and

    B±8=(t±4/t)².

By the [quadratic-field lag theorem](https://github.com/eliottcassidy2000/math/commit/8844b0b69bdaa667b03293cabe3bb354012c41ad), every generic quotient root has such a lift over F_(p²). A nonrational root and its conjugate therefore contribute a norm of a square to each endpoint product. These norms are squares in F_p, since the norm is multiplicative. The endpoint values are nonzero because the exceptional fibers were removed.

Consequently chi((-1)^m Q(-8)) is the parity sign of the (−,−) row, and chi((-1)^m Q(8)) is the parity sign of the union of (−,−) and (+,−). Using the endpoint formulas and that 16^m is a square gives A and C. The total number of rational roots is m modulo 2 as the other factors occur in pairs, giving the final row. Both subtypes in the (+,+) row remain pooled: this cannot replace their extra named square test. Combining with the discriminant instead gives that total modulo 4.

## A class-number congruence as a check

For r=3 or 7 let h denote the class number of Q(sqrt(−p)); [Euclid's count](https://github.com/eliottcassidy2000/abstract-structures/commit/641cc0606023ef61576af5f8539e73dcd560125f) gives respectively (3h−1)/2 and (h−1)/2 in the reflected (−,−) row. Thus the endpoint formula yields h ≡ 3A (mod 4) for r=3 and h ≡ A (mod 4) for r=7, with A interpreted as ±1. This is a congruence obtained by combining the already established count with the endpoint product, not a new class-number formula for h itself.

A direct enumeration of the quotient chart verified the three row parities at all 182 primes 5<=p<1100. At p=41 the row sizes (--,+-,++) are (0,1,2); at p=73 they are (0,4,1), despite the two primes agreeing modulo 32. No BSD conclusion.

```js
function read(p){
const m=p>>3,M=x=>(x%p+p)%p;function pow(a,n){let r=1;for(a=M(a);n;n>>=1,a=a*a%p)if(n&1)r=r*a%p;return r;}const inv=x=>pow(x,p-2), chi=x=>pow(x,(p-1)/2)===1?1:-1,g=M(({1:3,3:1,5:7,7:5})[p%8]*inv(8));
let a=1,b=1,C=[1];for(let j=0;j<m;j++){a=M(a*M(g+j)*inv(j+1));b=M(b*M(g-1-j)*inv(j+1));C.push(M(M(C[j]*(j-m))*M(j+g)*inv((j+1)**2)));}
let X={"--":0,"+-":0,"++":0,"-+":0};for(let B=0;B<p;B++){if(!M(B+8)||!M(B-8))continue;let z=M(16*inv(B+8)),r=0;for(let j=m;j>=0;j--)r=M(r*z+C[j]);if(!r)X[(chi(B+8)>0?"+":"-")+(chi(B-8)>0?"+":"-")]++;}
let am=chi(a),bm=chi(b);if(X["-+"]||((-1)**X["--"]!==am)||((-1)**X["+-"]!==am*bm)||((-1)**X["++"]!==(-1)**m*bm))throw Error(JSON.stringify({p,X,am,bm}));return {p,m,X,am,bm};}
for(let p=5;p<1100;p+=2)if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d))read(p);
```

## Follow-up: two class-number residues from the full Fricke census

[Weil's full Fricke count](https://github.com/eliottcassidy2000/math/commit/c024c5e2f31449e1e5d197d8240a6c52f9902a9b) turns the other two parity bits into class-number congruences. Put h1=h(−p), h2=h(−2p) for the class numbers of the corresponding quadratic **fields**, e=1[p≡3 mod4], v=1[p≡5 or 7 mod8]. Then

    h2 ≡ 2(e+v)+2(1−AC) mod 8     in all four classes;
    h1 ≡ 2v+2(1−(−1)^m C) mod 8   for p≡1 mod4.

Indeed his (+,−) count is (h2−2e−2v)/4, and when e=0 his (+,+) count is (h1−2v)/4. Finally let R modulo 4 be m if the quotient discriminant is square and m−2 otherwise. Let k=(1,6,1,4) for p modulo 8 equal to (1,3,5,7), respectively. The Fricke rational-root formula gives the coupled congruence

    k h1 + h2 ≡ 4(R+e+v) mod 16.

The endpoint products and discriminant thus recover these residues without listing the individual roots. As an independent check, reduced-form enumeration (discriminants −p or −4p for h1, and −8p for h2) agreed at every one of the 137 primes 5<=p<800. These are consequences of the Fricke class-number counts, not an independent proof of them.

Archive parallels: [binary characteristic forms](https://github.com/eliottcassidy2000/math/commit/339deb1feb14018d9eba1d1b61c9612bdae257a1) show how scalar coefficients retain some tournament observables and lose others; [the older signed-root resolvent](https://github.com/eliottcassidy2000/math/commit/2829451ea8f0467787566ab164ceaaeb5826f845) separates pair sign data from root permutations; [square-sum reflection orbits](https://github.com/eliottcassidy2000/math/commit/e34a31e05585719a17565c1ab8acc35c44db7054) distinguish individually named reflections from the translation obtained by composing them. Here it is the field norm, not a heuristic symmetry count, that cancels the conjugate pairs.
