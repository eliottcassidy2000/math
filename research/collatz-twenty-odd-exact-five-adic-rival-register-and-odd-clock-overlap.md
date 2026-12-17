# The actual Pell clock is uniform in the scaled rival root, not the chord phase

For the named twenty-odd, 29-step repair, [the local chord-root calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/4279c708b04281a6a0cb38fe969beb7694dd9e27/research/collatz-twenty-odd-exact-five-adic-reverse-word-measures.md) gives a 1/6 square-phase mass *before* Pell marking. On **every actual marked orbit for that same word**, the signed **rival** root divided by 5 is instead an exact 5-adic register. Moreover the full signed read mod 8191 reveals exactly its first 5-adic digit, while a read at 65537 (even to higher prime-power precision) reveals none. Cooling parity and either dyadic bridge restriction likewise reveal no 5-adic digit when imposed alone.

## Valuation proof

Use the same norm X²−KY²=N, marks X=32768c and Y=9r, and stride F=ε^24576 as in the [continued-fraction proof](https://github.com/eliottcassidy2000/math/blob/917fcd023cdfd66a9aa51b2730cc6a5878432e35/research/collatz-twenty-odd-cooling-branches-first-odd-modulus-65537.md). Here c is the chord root and r the signed rival root. Since 5 divides c and K has exact 5-adic valuation one while N has valuation two, reducing the norm mod 25 forces 5 to divide Y. Write x=X/5, y=Y/5 and divide the norm by 25. We have x²≡N/25≡4 mod 5, hence x is a unit. The exact replay gives F=(91,81) mod 125, in coordinates a+b√K. In particular a≡b≡1 mod 5; the first digit of x is frozen and y advances by x mod 5.

For j≠0, let a_j+b_j√K=F^j. Then
`v_5(b_j)=v_5(j),   v_5(a_j−1)=1+2v_5(j).`
For raising to the fifth power the imaginary coefficient is 5a^4 b + 10a²b³K + b⁵K². The leading term has strictly smaller valuation than the other two, so each fifth power adds exactly one. Raising to a positive exponent prime to 5 preserves the valuation of b: the leading contribution is a unit times b, and the higher terms have an extra factor K. Negative powers just negate the imaginary coefficient. The second identity then follows from (a_j−1)(a_j+1)=K b_j², since a_j≡1 mod 5. Now for two orbit indexes h,l,
`y(h)−y(l)=b_(h−l) x(l)+(a_(h−l)−1)y(l).`
The first term has valuation v_5(h−l) and the second is strictly deeper. Thus r(h)/5=y(h)/9 is an isometry on the index. Over one index period 5^s it takes every residue mod 5^s exactly once. This proves exact uniformity also on any fixed dyadic index class, by CRT. No claim about general Collatz seed density is involved.

For example the rival endpoint r²/25 has first digit 0,1,4 in proportions **1/5,2/5,2/5** along these index classes. Sampling a uniform local chord-root digit and *conditioning* its formal endpoint to be square instead gives **1/25,12/25,12/25**: within either of the two local chord disks, the divided endpoint is Haar-uniform; its square mass is 5/12, with 1/60 at first digit zero. Thus the two sampling models are not interchangeable.

## What the odd reads retain

At 65537 the stride order is 8; at higher 65537-adic precision it can grow only by powers of 65537. Such a period is coprime to 5, so any residue or character report derived from this orbit leaves the whole 5-adic register uniform. At **8191**, on this same twenty-odd orbit, the exact stride order is **195=3·5·13**, with N nonzero mod 8191. The full signed pair therefore determines the index mod 195 and thus the first digit of r/5. Higher 8191-adic precision can grow the period only by powers of 8191, so it cannot reveal the second digit. This describes a full signed read; an unsigned observation can lose information. The signed chord root c/5 itself is fixed mod 5 on each ray, so no within-ray observation can separate its frozen sign class. The moving register is the rival root.

Append to the pinned continued-fraction replay:
```js

const [,A5]=unit([125n,8191n]),C5=pow(A5[0],24576n,125n);
if(String(C5)!=="91,81"||D%25n!==5n||N%25n||N/25n%5n!==4n)throw Error("5-adic room");
const q=8191n,B=pow(A5[1],24576n,q);
if(String(B)!=="6035,5197"||String(pow(B,195n,q))!=="1,0"||
 [3n,5n,13n].some(l=>String(pow(B,195n/l,q))==="1,0")||N%q===0n)
 throw Error("8191 order");
```

None of these observations replaces the marked integer Pell proof, or certifies a shorter inverse word.
