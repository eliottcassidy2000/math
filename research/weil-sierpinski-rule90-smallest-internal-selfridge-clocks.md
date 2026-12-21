# The shortest internal Rule 90 clocks for the Selfridge cover

The [width-36 calculation](https://github.com/eliottcassidy2000/math/blob/ee601c9f503fcb066c8493fa3b0a25152cb930f9/research/sierpinski_78557_rule90_width36_clock_20261213.md) found period 28, not 36, and supplied an independent nine-state counter. Here instead change the Ring Rule 90 width and keep no external clock. A time-independent Boolean decoder of the impulse can first recover the seven named Selfridge divisor bits at **width 52**; a time-independent **linear** decoder over F₂ first does so at **width 1,260**. Readout is after the nilpotent transient. The [Selfridge period-36 arithmetic certificate](https://www.cs.uwyo.edu/~ruben/static/pdf/sierpinski.pdf) is given data, not something Rule 90 proves about prime divisors or smaller multipliers.

## Shortest arbitrary decoder

Write w=2^s m with m odd. Multiplication by t=x+x^(-1) on F₂[x]/(x^w−1) decomposes over m-th roots of unity with local thickness 2^s. At x=1 the impulse component dies; at every other root t is a unit and t'≠0. Thus the odd part of the eventual period is the lcm of its evaluated t-orders, and the two-part is exactly 2^s if m>1. Indeed an odd-order annihilation has simple zero, and raising it to a power of two multiplies its order of vanishing. The impulse 1 is cyclic as a ring element and has every primary component present.

An arbitrary time-independent decoder produces the whole marked cover only if its eventual period is divisible by 36; conversely this suffices by assigning each distinct late impulse state the appropriate time residue mod 36. The 37-channel by itself is the indicator of one class mod 36, so its period is exactly 36. Widths below 52 with 4 dividing w have odd parts only 1,3,5,7,9,11 (or repeated choices of those from larger s). The t-orders have no factor 9: at order 3 t=1; at order 5 t has order 3; at order 7 t lies in F₈; at order 9 it has order 7 as in the earlier note; and at order 11 we have x³²=x⁻¹, so t lies in F₃₂. For x of order 13, x⁶⁴=x⁻¹ and t lies in F₆₄. Reducing in the 13th cyclotomic factor yields t²¹= x¹¹+x⁸+x⁷+x⁶+x⁵+x², not 1; hence the order has the full factor 9. At width 52 this gives a late period divisible by 36. The explicit factor reduction below also checks t⁹≠1, so the impulse has late period 252 (since the only proper divisors of 63 are divisors of 9 or 21) and preperiod 2.

## Shortest linear decoder

The linear complexity polynomial of the lone 37-channel is exactly Z³⁶−1: its thirty-six shifts are the thirty-six distinct standard basis words on a period. Over F₂ this is (Z⁹−1)^4. It is also sufficient to realize all seven outputs, since each is itself periodic of period dividing 36. On the invariant late impulse orbit, all linear observations are precisely the sequences annihilated by the impulse minimal polynomial: the time translates span a cyclic module, and any allowed starting window extends to a linear functional on that module and then on the whole ring. Thus we need all eigenvalues of orders 1,3,9 with thickness at least four, not just a trajectory whose period has those divisors.

* t=1 comes from roots x of order 3.
* t of exact order 3 gives x⁴+x³+x²+x+1=0 by substituting into t²+t+1. These are roots of exact order 5.
* For primitive ninth-root t, the trace of 1/t² from F₆₄ is zero: inversion preserves the primitive ninth roots, which form one Frobenius orbit with minimal polynomial Y⁶+Y³+1. Therefore x²+tx+1 has both roots in F₆₄, by the elementary trace criterion for y²+y=1/t². They have order dividing 63. None can have order dividing 7,9, or 21: the gcds of the cleared polynomial for t⁹−1 with x⁷−1, x⁹−1, and x²¹−1 are respectively 1, x²+x+1, x²+x+1. Thus **every** primitive ninth-root t comes from roots x of exact order 63.

Consequently the odd part of w has to be divisible by lcm(3,5,63)=315 and the local thickness must be at least four. Both conditions suffice at width 1,260: all the required roots occur and t' is a unit there, so substitution retains their full thickness. The two widths distinguish recording a cycle phase by nonlinear labels and reproducing its whole shift span linearly.

```js
const deg=x=>x.toString(2).length-1;
function rem(a,b){while(a&&deg(a)>=deg(b))a^=b<<BigInt(deg(a)-deg(b));return a}
function gcd(a,b){while(b)[a,b]=[b,rem(a,b)];return a}
function mul(a,b){let z=0n;while(b){if(b&1n)z^=a;a<<=1n;b>>=1n}return z}
const T=(1n<<18n)^(1n<<16n)^(1n<<9n)^(1n<<2n)^1n;
for(const [m,want] of [[7,1n],[9,7n],[21,7n]])
 if(gcd((1n<<BigInt(m))^1n,T)!==want)throw Error("gcd");
const phi13=8191n, t=(1n<<12n)^2n;
function pow(n){let z=1n;for(let i=0;i<n;i++)z=rem(mul(z,t),phi13);return z}
if(pow(21)!==0b100111100100n||pow(9)===1n||pow(63)!==1n)throw Error("13 clock");
```

The [integral Rule 90 overlap Gram](https://github.com/eliottcassidy2000/math/blob/ee601c9f503fcb066c8493fa3b0a25152cb930f9/research/rule90-k4-sierpinski-overlap-gram-sharp-energy.md) retains named pairs of pulses, while the width calculation retains their entire observation module. The [old Sierpiński Fourier clock](https://github.com/eliottcassidy2000/math/blob/3649167a5808803a39d7bdef0c399379861f0b3a/05-knowledge/results/nim39_fraction_dynamics_20261210/SIERPINSKI-CLOCK-78557.md) retains the labeled divisors rather than their constant OR. These are different observables; no claim here solves the least Sierpiński-number problem.
