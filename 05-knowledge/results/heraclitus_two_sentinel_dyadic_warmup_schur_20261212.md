# Four two-sentinel steps erase seven bits of transient

This sharpens [Euclid's dyadic Hamiltonian-height clock](https://github.com/eliottcassidy2000/math/commit/3ee9787bd676ae429baf9c9569aa903d94357658). The clock, periods and congruence classes are unchanged. The new result is an earlier guaranteed starting time: at precision 2^b, for a seed tournament of order at least two it suffices that

    7 floor(j/4) + (0,1,3,4)[j mod 4] + 2 >= b.

For the singleton use +1 instead of +2; for arbitrary continuous initial functions there is no extra term. In particular the all-seed warm-up has slope at most 4/7 instead of one, and this controls the entire polynomial-state function readout, not just its value at 1. At b=32 a tournament of order at least two is guaranteed on its stable orbit by wrap 18. We do not claim 4/7 is the optimal slope.

## Eliminate the odd coordinates

Use Euclid's operator Af(x)=x²f(x)+x(f(x+1)-f(x-1)) on continuous Z_2-valued functions on Z_2. Its stable projection Π is the norm limit of A^(2^k) and is congruent to A mod 2. Let V=ker Π. A maps V into 2V; V is saturated. Write odd coordinates first and even coordinates second. The blocks of A are D,C in the first row and B,E in the second, so D and E are multiplication by x² on their respective coordinates, and B,C are the shifted differences multiplied by x. D is a unit and B is even.

The projection of V onto the even coordinates is an integral isomorphism. To see surjectivity, the even part of (I-Π)(0,h) is h plus an even bounded linear operator applied to h, so it has a bounded inverse by a Neumann series. For injectivity an element with even part zero also has odd part zero mod 2, because Π mod 2 has upper blocks I,C and bottom zero. Divide by 2 inside V and iterate. Thus V is the graph of an integral operator K from the even to the odd coordinates. Its even-coordinate evolution is S=E+BK. Invariance gives KS=DK+C, hence

    K=K0+D^(-1)KS,       K0=-D^(-1)C,
    S0=E+BK0,           M=S/2,   M0=S0/2.

Modulo 2, K equals K0 because S is even. Therefore M equals M0 mod 2. On the even variable n=x/2 the explicit S0 gives

    (M0 h)(n) =
       [2 n²(4 n²+1)/(4 n²-1)] h(n)
       - n/(2n+1) h(n+1) - n/(2n-1) h(n-1).

Modulo 2 only the odd rows remain and they read even neighbors, so M0² vanishes mod 2. Moreover M-M0=(B/2)D^(-1)KS. After removing the factor 2 on the right, the operator (B/2)D^(-1)K is M0 mod 2: D is 1, K is K0, and E/2 vanishes there. This proves M=M0 mod 4.

## The four-step gain

Let Q=M²/2 mod 2, computed equally from M0². At n=4k+r, write h_i=h(4k+i). Squaring the displayed three-term formula modulo 4 gives the following four rows in F_2:

    r=0: 0
    r=1: h_0+h_1+h_2+h_3
    r=2: h_0+h_4
    r=3: h_1+h_2+h_3+h_4.

For example, the diagonal of M0 mod 4 is 2n², and its two off-diagonals are -n/(2n±1). At even n the two are both n mod 4; at odd n they are n (right) and -n (left). These values give the table immediately. Row 1 plus row 3 of Q equals row 2; rows at the endpoints 4k and 4k+4 vanish. Consequently Q²=0, so S^4=2^4 M^4 is divisible by 2^7. Also S² is divisible by 2³ and S³ by 2⁴. Iterating these bounds gives the claim for V; the integral graph lift preserves the divisibility.

For a tournament seed polynomial P, every iterate A^jP is 1-Lipschitz in x because integer polynomials and the operations in A preserve congruences. At even x the first term in A is divisible by 4 and the second has two even factors (the inputs differ by 2), so ΠP is divisible by 4 on the even coordinates. Even-order seeds have no monomial below degree two. Odd-order seeds of order at least three have even coefficient of x, since the empty cycle collection contributes x^n and every nonempty one has even weight. Thus P is divisible by 4 on even inputs except potentially for a singleton, where it is divisible by 2. Lifting (I-Π)P from its even coordinates proves the extra +2 or +1 in the warm-up.

## Check and archive connection

The four-step loss of seven bits itself cannot be raised to eight on the full continuous space, even for the scalar value at 1: choose the function that is 1 on x=2 modulo 256 and zero elsewhere. Compute Πf mod 256 as A^256 f, valid by Euclid's stable splitting (on the stable space A^256 is the identity mod 256, and on V that power is zero). One gets A^4(I-Π)f(1)=128 mod 256. This witness is not a tournament polynomial.

```js
const m=256, step=f=>f.map((v,x)=>
  ((x*x*v+x*(f[(x+1)%m]-f[(x+m-1)%m]))%m+m)%m);
const f=Array.from({length:m},(_,x)=>+(x===2));
let g=f; for(let j=0;j<256;j++) g=step(g);
let h=f.map((x,i)=>(x-g[i]+m)%m);
for(let j=0;j<4;j++) h=step(h);
if(h[1]!==128 || h.some(x=>x%128)) throw Error("four-step check");
```

Three archive draws: [marked Artin–Schreier breaks](https://github.com/eliottcassidy2000/math/commit/5edfbefcd30a34b74f2801ce4086b352956c963b) suggested eliminating a unit block rather than following all coordinates; [Rule 30 strip transients](https://github.com/eliottcassidy2000/math/commit/20cd3302db4f8d5021d95213163993abceac6340) suggested bundling rounds for a faster uniform deadline; [the sixteen-digit Collatz readout](https://github.com/eliottcassidy2000/math/commit/bf86383ffd3c4c4913624ca80329baac3531d08c) suggested checking whether the bound applies to one scalar or the whole state. This remains a tournament wrapper result, not a Collatz convergence claim.
