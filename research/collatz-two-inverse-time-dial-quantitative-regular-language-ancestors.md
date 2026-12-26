# Two-inverse-step exact time steering and quantitative regular-language ancestor counts

2026-12-26. Independently simplifies the [unrestricted time dial audit](https://github.com/eliottcassidy2000/each-problem/commit/a9130f4204926947e2bd34275ad4b920237457b7) and [automatic macro root-support theorem](https://github.com/eliottcassidy2000/each-problem/commit/fbe39e3d645b7ed424f0f530f9124f4de956d303). The new conclusion is quantitative: every positive-upper-density regular numeral language contains at least c X^p actual bounded-height ancestors of every fixed positive 3-unit, uniformly for large X, with any specified native-time residue; p>.86250210 from the independently checked bank. The proof uses the [fixed-displacement Haar synchronization theorem](https://github.com/eliottcassidy2000/each-problem/commit/95bcc4d23975cab2104638ee1f85eb38b76e7d62) and [physical inverse frontier](https://github.com/eliottcassidy2000/math/commit/bec04856c5aa824936240800c9688fda5f45d531) rather than density-one convergence. Ordinary Collatz is not assumed or proved.

## 1. Two inverse odd moves give an independent clock dial

Let w be any positive integer coprime to 3, r any unit residue mod3^s (s≥1), and choose desired total shortcut time τ mod R, R≥1. Choose integer K≥s+2, B=2·3^(K−1), and any representative τ. The number

    2^τ w − 3(3r+1)

is a unit modulo 3^K. Since 2 generates its unit group, choose positive e2 such that

    2^e2 ≡ 2^τ w − 3(3r+1) mod3^K.

Then choose positive e1 satisfying e1≡τ−e2 mod lcm(B,R). Both e1 and e2 can independently be made as large as desired by increments of their respective moduli. With

    u=(2^e1 w−1)/3,   v=(2^e2 u−1)/3,

the congruences give u≡2^(−e2)(3r+1) mod3^(K−1), and v≡r mod3^(K−2). Thus both are integral positive odd 3-units (take e1,e2≥2); T^(e1+e2)v=w under the shortcut. Total elapsed time is τ modR. For no residue restriction use s=1 and r=1. This presents the clock and residue dial in TWO moves, with no special root, no dependence on the Collatz phase, and no need to visit two auxiliary residue loops.

For a prescribed modulus R and target s all exponents can be chosen in bounded positive intervals independent of w,τ: choose e2≤B+constant, then e1≤lcm(B,R)+constant. Increase lower endpoints if a uniform small real logarithmic correction is wanted. The absolute growth factor is then bounded above and below by positive constants. This uniform bounded-cost property is important below.

## 2. Uniform bounded-cost mantissa steering

Fix numeral base b≥2, digit-length period H, an open interval of log_b y modulo H, residue r mod3^s and time residue τ mod R. Starting from any sufficiently large positive 3-unit w one can find a literal inverse ancestor v satisfying all tests, with

    w≤v≤Cw,  elapsed physical steps ≤C,

and all intermediate values ≤Cw, where C depends only on the fixed tests, not on w. This strengthens the mere existence at arbitrarily large heights.

If b=2^j, choose log modulus D=lcm(R,jH). First use the two-move theorem with time τ modR (choose any fixed compatible residue modD) to land at r. For subsequent two-move packets impose time 0 modulo D and the same target residue r. Each log2 increment is E−2 log2 3 plus the two terms log2(1−1/(2^e w)) from the literal inverse moves. The modular increment is −2 log2 3 plus O(1/w), uniformly for the bounded e choices. Irrational rotation by −2log2 3 modulo D has a finite orbit segment forming a sufficiently fine net of the circle; the length J depends only on the prescribed open target interval. Thus for all starting heights large enough, among the first J packets one hits the interior of the desired log_b phase interval. Use a strict interior margin so the total O(J/w) error is harmless. The packet count, exponents and multiplied height are uniformly bounded by constants.

If b is not a power of two, after the first two inverse moves, add doublings by a multiple Q of R and ord_(3^s)(2). They preserve target residue and time modulo R. Since log_b 2 is irrational, rotation by Q log_b 2 modulo H admits a finite net, so a bounded number of these increments suffices. Positivity and height/elapsed bounds are explicit in either case. For fixed small w, arbitrary large representatives are obtained by continuing packets (choose real error summable, or simply grow and then apply the uniform lemma again), or by doublings in the non-power-of-two case. The theorem used below only requires the uniform large-w version.

## 3. Synchronized interval transport and the DFA read

Fix a base-b regular language L of positive upper density among positive integers (canonical digits). In some reachable closed strongly connected class of its DFA there is an accepting-output state q: a transient-state probability tends to zero with digit length, and a positive upper density of accepted integers requires some closed class to accept. Take a finite leading prefix P entering that class. Its cyclic period is H. Choose a final digit length residue modulo H so that q is in the final cyclic subclass, and choose k large enough that the standard irreducible periodic reachability property sends every state of the required predecessor subclass to q along some length-k suffix. This follows from the gcd period and finite graph eventual path-length property, not from a synchronizing automaton assumption.

Take interval length L0=2 b^k. By the fixed-displacement Haar synchronization theorem and a union bound over shifts 1,...,L0−1, there are a **finite** time t and a dyadic residue r0 mod2^t such that all x,x+1,...,x+L0−1 from that cylinder share exactly the same T^t endpoint and cumulative odd count s. For the base x the endpoint is

    y=(3^s x+C0)/2^t.

On x=r0+2^t z this is y0+3^s z, with y0 a unit mod3 if s>0 (the last odd intercept summand is a power of2). If s=0 no residue restriction is needed; use any unit. Therefore every y in this progression pulls back to an integer x in the required cylinder; for large y it is positive. There is no independent parity assumption about different members of the interval.

Given any sufficiently large actual 3-unit w, use Section2 to choose y in that endpoint residue class with T^E y=w and with any desired E mod R (chosen to offset t). Choose its log_b phase in an open interior subinterval so x=(2^t y−C0)/3^s has leading prefix P and final digit length in the selected congruence mod H. The affine change of height shifts log_b by a constant plus O(1/y), so eventually the whole L0 interval lies strictly inside the cone at that same digit length. It contains a complete b^k-aligned suffix block. The starting state of that block is in the required predecessor cyclic subclass; one of its suffixes reaches q. Thus some n in [x,x+L0−1] belongs to L and T^(t+E)n=w with the required total time residue. All n in the cylinder have the same physical endpoint, not merely the same f image. The constants t,k and all predecessor steering parameters are fixed for the language and chosen residue R. Consequently there is a uniform C_L,R such that for every sufficiently large 3-unit w and every target residue τ one can select n∈L with

    c w≤n≤C w,  T^j n=w, j≤C, j≡τ modR,
    max_{0≤i≤j} T^i n≤Cw.

Here c>0, C<∞ are independent of w,τ. During the t-step synchronization prefix the height is at most (3/2)^t(x+L0+3); during the bounded inverse tail it is bounded by a constant times w. Fixed small roots are covered by first growing a literal unit ancestor (two inverse moves repeated) and then applying the large-root construction.

This same proof with **one output of a closed DFA class** instead of language acceptance re-proves the automatic macro classification: fix that source color c and a late recurrent macro boundary τ modR; land the synchronized block at ANY positive 3-unit w exactly on this boundary. Its chosen source sees a fixed recurrent label B at that time, so f(w)=B. Positive integers all enter the 3-units after at most their initial halvings and one odd step, so the macro graph has just that fixed root. It avoids assuming an already recurrent or positive-density root class. This is an automatic finite-factor theorem, not a universal computation obstruction or ordinary Collatz proof.

## 4. Quantitative distribution of accepted inverse ancestors

Let p=−log2(.55)+ln(1.00015)/ln(2^40/3)=.862502109149... from the independently replayed strict [physical inverse bank theorem](https://github.com/eliottcassidy2000/math/commit/bec04856c5aa824936240800c9688fda5f45d531). For any fixed positive 3-unit w, every sufficiently large Y has at least c_w Y^p distinct positive odd unit frontier endpoints m reaching w, all physical intermediate values ≤Y and ordinary time O(log Y). This is the odd frontier in that theorem before the optional dyadic shell lift; its original proof counts them directly. For even w, first choose a nonperiodic odd unit ancestor and append its fixed path to w. Take Y=X/C1 so the steering construction below stays under X. Each frontier m can be chosen ≥c_1Y, hence meets the large-root requirement.

For each m apply Section3 to obtain n∈L reaching m in at most C native shortcut steps; choose the time residue to offset its known forward time from m to w, so that overall n lands at w in any prescribed shortcut-time residue modulo R. All intermediates are ≤X after choosing C1 large enough, and n is between c'X and X. Shortcut time is O(log X) because the frontier time was even bounded in ordinary iterations, and added time is constant. If two m yield the same n, they are distinct endpoints along its first C physical shortcut steps. At most C+1 such m can correspond to one n. Thus

    #{n in L ∩ [c'X,X]: n hits w within O(log X), 
         all intermediates ≤X, and hitting time ≡τ modR} ≥ c'' X^p.

Constants may be very small and depend on language, w, R; exponent p is unchanged. If w lies in an actual nonconvergent orbit, all these accepted n are nonconvergent. Consequently a Collatz-equivalent proof target is now to show that **one positive-upper-density regular numeral language has o(X^p) nonconvergent seeds up to X**. It is not necessary to prove that every accepted seed converges. The converse under Collatz is immediate. This does not yet establish that exception bound for any language.

## 5. Finite CRT audit

For s=1..3, R=1..16, w=1..20 coprime3, every unit r mod3^s and τ=0..R−1, the two-inverse modular congruence was independently checked in 49,504 cases. The following integer code proves the asserted modular identities on those charts; the general proof is Section1.
```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
let checks=0;
for(let s=1;s<=3;s++)for(let R=1;R<=16;R++){
 let K=s+2,rr=R,z=0;while(rr%3===0){rr/=3;z++}
 K=Math.max(K,z+1);let M=3**K,B=2*3**(K-1),H=gcd(B,R),p=[1],logs=new Map([[1,0]]);
 for(let i=1;i<B;i++){p.push(2*p[i-1]%M);logs.set(p[i],i)}
 for(let w=1;w<=20;w++)if(w%3)for(let r=1;r<3**s;r++)if(r%3)for(let T=0;T<R;T++){
  let e2=logs.get(((p[T%B]*w-3*(3*r+1))%M+M)%M),e1=((T-e2)%B+B)%B;
  let k=0;while((e1+k*B+e2-T)%R)k++;
  let u=(p[e1]*w-1)/3,V=(p[e2]*u-1)/3;
  if(!Number.isInteger(V)||((V-r)%3**s)!==0||(e1+k*B+e2-T)%R)throw Error("steer");
  checks++
 }
}
console.log(checks)
```

## Scope and archive connection

[Exact interval synchronization](https://github.com/eliottcassidy2000/each-problem/commit/95bcc4d23975cab2104638ee1f85eb38b76e7d62) is a separately established Haar theorem on fixed ordinary displacements; its use here is finite (choose one actual dyadic cylinder for any fixed block length). [Older constructive chain anchor](https://github.com/eliottcassidy2000/math/commit/c02c211d7131e85c5c69a762289faabab3915130) motivates actual landing, not a surrogate. [Shared-address precision](https://github.com/eliottcassidy2000/math/commit/8d68667e00ee81d2897442dd692e81fe409846ac) distinguishes fixed physical carrier vs independent reads. [Strict weighted physical frontier](https://github.com/eliottcassidy2000/math/commit/bec04856c5aa824936240800c9688fda5f45d531) supplies the polynomial-size bank; the new bounded multiplier and bounded preimage count transfer that exponent to every positive-density regular language. Larger independently certified exponents transfer identically. No best-known exponent or universal convergence assertion.