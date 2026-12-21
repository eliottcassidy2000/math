# The Angry Bird return series supplies one of Selfridge's two trits

The [Angry Bird preprint, 2612.03566v1](https://hexagonmath.org/pdf/2612.03566v1) uses a finite state-sum verification on a self-similar graph and identifies the resulting endomorphism algebras with graph path algebras. We use only the reported walk-count generating function F(t)=(1−t²C(t+t²))^−1; the following are independent identities about that series, not a verification of the categorical construction. Compare the [width-36 Rule 90 calculation](sierpinski_78557_rule90_width36_clock_20261213.md) and the [separation between OR coverage and XOR](petersen_singer_rule90_sierpinski_73_20261213.md).

## Exact dyadic period, with a sharp transient subsequence

Let Y=(1+t)C(t+t²). The Catalan equation gives Y=1+t+tY², so
    Z=(Y−1)/2 satisfies Z=t+2tZ+2tZ².
There is also an exact rationalization
    F=(1+t²Y)/(1+t³).
Indeed put C0=C(t+t²); the other formal algebraic root is C1=1/(t+t²)−C0. Then (1−t²C0)(1−t²C1)=1−t+t², and 1−t²C1=(1+t²Y)/(1+t). Both resulting identities hold in formal series.

Modulo two Y=1, so F=(1+t²)/(1+t³): its coefficients are exactly 1,0,1 repeated from the start. At every precision 2^k, Y is a polynomial modulo 2^k. To see the precise growth bound expand Z as a formal solution of Z=t+utZ+utZ² and substitute u=2: the coefficient of u^r has degree at most 2r+1, with leading coefficient C_r. Thus for k≥2, deg(Y mod 2^k)≤2k−3. The bound is attained at k=2^s+1 (s≥0), since then r=k−2=2^s−1 and C_r is odd. For those k, no lower r can supply that top degree. If writing D_k=deg(Y mod 2^k), the **exact eventual preperiod** of F modulo 2^k is D_k: (1−t^6)F=(1−t³)(1+t²Y) has degree D_k+5, so the last failed six-step equality begins at index D_k−1. For k≥2 the minimal eventual period is exactly six: the period-three word survives mod 2, and mod 4 the late relation is f_(n+3)=−f_n with at least one odd phase, ruling out three. Mod 2 it is three with no transient.

## A three-state driven seam is enough, and necessary

At the Selfridge width the Rule 90 impulse has late period 28 and supplies n mod 4. Consecutive binary Angry Bird returns have pairs (1,0),(0,1),(1,1), which supply n mod 3 with no additional state. Add one trit driven by this clock: increment it on the mod-3 wrap and leave it unchanged on the other two phases. Initialized consistently, it holds floor(n/3) mod 3. The base trit and the driven one now supply n mod 9, so CRT with n mod 4 yields the full marked period-36 Selfridge exponent. The actual seven prime-divisor channels are evaluated from that exponent; no use of parity replaces their union.

Why no two-state driven seam can work: the periodic driving inputs have joint period dividing 84, whether one reads the mod-2 or any fixed dyadic precision of the return series. After every block of length 84 the state evolves by iteration of one map on the finite seam space. Its eventual cycle must have length divisible by three, since a phase output of exact period 36 must divide the eventual joint period 84 times that cycle length. Thus at least three states are necessary. If the added clock is forced to be independent of the drive, its own period must still be divisible by nine, not by three alone. This is a marked observer construction for the known covering, not a minimality claim for 78,557 or an identification of the two triangles.

## Direct replay up to 2^12

```js
const M=100,Y=[1n,2n],F=[];
for(let n=2;n<M;n++){
 let v=0n;for(let j=0;j<n;j++)v+=Y[j]*Y[n-1-j];Y.push(v);
}
for(let n=0;n<M;n++)F[n]=(n===0?1n:n>=2?Y[n-2]:0n)-(n>=3?F[n-3]:0n);
for(let k=1;k<=12;k++){
 const mod=1n<<BigInt(k),d=Y.findLastIndex(y=>y%mod!==0n);
 if(d>(k===1?0:2*k-3))throw Error("degree");
 const p=k===1?3:6;
 if(!F.slice(d,M-p).every((f,i)=>(f-F[d+i+p])%mod===0n))throw Error("period");
 if(d && (F[d-1]-F[d-1+p])%mod===0n)throw Error("preperiod");
 if(k>=2 && F.slice(d,M-3).every((f,i)=>(f-F[d+i+3])%mod===0n))throw Error("half-period");
}
const pairs=[[1n,0n],[0n,1n],[1n,1n]], cls=[[2,0],[4,1],[3,1],[12,11],[18,15],[36,27],[9,3]];
let high=0;
for(let n=0;n<84;n++){
 const lo=pairs.findIndex(([a,b])=>a===(F[n]&1n)&&b===(F[n+1]&1n));
 if(lo!==n%3)throw Error("lookup");
 const r=(9*(n%4)+28*(lo+3*high))%36;
 if(r!==n%36||!cls.some(([d,a])=>r%d===a))throw Error("marked cover");
 if(lo===2)high=(high+1)%3;
}
```

## Stable numerical phases

The eventual coefficients on residues 0 through 5 converge 2-adically to (5,4,−1,−5,−4,1)/3. An independent derivation of these phases was also obtained in the seminar. Here is the direct calculation in the rationalized coordinate above. Put R=t²−t+1, so 1+t³=(1+t)R. In the ring of 2-adic series that are polynomial modulo every 2^k, reduce Y modulo these monic factors. At t=−1 the odd fixed point of Y=1+t+tY² is −1. Modulo R, the odd fixed point is Y=(1+t)/t², since t³=−1. In both quotient rings uniqueness follows by subtracting two equations: the difference is multiplied by the unit 1−t(Y₁+Y₂). Therefore the numerator 1+t²Y vanishes modulo (1+t), and is 2+t modulo R. As (1+t)(2−t)=3 modulo R, the numerator minus (1+t)(5−t)/3 is divisible by both monic factors. The factors are coprime over Z₂ (R(−1)=3), so division by their product leaves a series polynomial modulo every 2^k. Thus F−(5−t)/(3R) is zero eventually at every such precision, giving the six-term limit.
