# Quantitative finite-chart returns on an actual rising Collatz orbit

This is a regression test for the [Zero-Regiment physical handoff](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/05_MULTI_STEP_2ADIC_CYLINDERS.md), not an obstruction to a stopping-time proof. Every orbit used below is only certified up to a finite horizon.

Fix a low-bit width B, odd modulus M, shell period K, and any open binary-mantissa interval. Prescribe a shell phase and a residue modulo the part M0 of M coprime to 3. Write M=3^v M0 and put L=ord_M0(9/8), with L=1 if M0=1. Choose a closed interior interval in logarithmic mantissa coordinates with center θ and half-width 0<η<1/4. For each integer R>=1, there is a genuine rising run with R+1 exactly equally spaced checkpoints in this chart, with packet spacing j at most

    L ceil(4 K R / η).

Their starting bit length is at most 3R L ceil(4KR/η)+O(1), where the constant depends only on the fixed chart, not R. Thus R returns can be certified on seeds with quadratically many bits. Here is a constructive proof.

Let α=log₂(9/8). Compare the Q+1 fractional parts k L α/K, 0<=k<=Q=ceil(4KR/η). Pigeonholing into Q equal intervals gives a j=L h, 1<=h<=Q, with |jα−K a|<=K/Q<=η/(4R) for an integer a. Take J=Rj. Impose on m the fixed dyadic condition m≡0 mod 2^max(B,3), the ternary condition m≡0 mod 3^v, and solve 8^J m−5≡z mod M0 for the prescribed residue z. These form one CRT class modulo a fixed P=2^max(B,3) M. Because j is a multiple of L, all checkpoints inherit the same z. No residue condition is being imposed on successively unrelated seeds.

Choose m in that CRT class with log₂m in [N+θ−η/4,N+θ+η/4]. Choose N mod K so 3J+N+1 has the prescribed bit-length phase. There is always such an m for some N from a bounded interval independent of R: choose the interval of K consecutive integers sufficiently large that the raw interval for m has width exceeding P and that subtracting 5 changes the log by less than η/4. Applying the exact accelerated odd Collatz block with valuations (1,2) i times from x₀=8^Jm−5 gives x_i=8^(J−i)9^i m−5 for 0<=i<=J. Indeed for i<J write x_i=8u−5 with u even; the two exact odd valuations are 1,2, and the odd endpoint is 9u−5>8u−5. At all selected times i=kj the difference from the desired logarithmic mantissa is at most 3η/4 after accounting for the shell turns and the subtraction of 5. The shell phase follows from the same margin. The largest endpoint remains in the actual increasing run, not in a separately constructed chart. At every checkpoint x_i≡−5 mod 2^B and v₂(x_i+1)=2, while modulo 3^v the value is −5.

## Exact fixture

With B=8, M=35, K=3, R=5, j=1536 and m=22550016, the bit lengths are 23065, 23326, 23587, 23848, 24109 and 24370. At all six checkpoints: low byte 251, residue 1 mod 35, leading bits 101, shell phase 1, fuel 2. Exact independent replay:

```js
const sizes=[23065,23326,23587,23848,24109,24370];
for(let k=0n;k<=5n;k++){
 const i=1536n*k,x=8n**(7680n-i)*9n**i*22550016n-5n;
 const bits=x.toString(2);
 if(bits.length!==sizes[Number(k)] || bits.length%3!==1 ||
    bits.slice(0,3)!=="101" || x%35n!==1n || x%256n!==251n ||
    (x+1n)%8n!==4n)throw Error("chart");
}
```

Any potential nondecreasing in physical size within each such finite chart fiber fails to decrease at every complete physical streak-and-drop packet. The construction neither finds a positive cycle nor proves that any fixed orbit ascends forever. In particular a first-passage certificate or a genuinely unbounded register is not ruled out.

The [odd-prime return clock](https://github.com/eliottcassidy2000/math/commit/4d15f00c7c8c4655d002ddc364b6aca8e6d4d6ed) keeps the named arithmetic return; [deep cubic shell phases](https://github.com/eliottcassidy2000/math/commit/02543e9e0b22efe1f84eade5d5628e2d54db3166) distinguish relative shell position from height; [the Farey chamber law](https://github.com/eliottcassidy2000/math/commit/b3313415b4cf8b601f1d21a80747906a0f92697e) supplies the return-in-an-interior picture. The new ingredient is simultaneous exact arithmetic and real-shell recurrence with an explicit bit budget.
