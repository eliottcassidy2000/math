# Two-fixed-bit Collatz reflection chart: palindromic halves excluded at all lengths

This finishes the self-reflected-half special case across all three cyclic reflection types, complementing [the odd-center theorem](https://github.com/eliottcassidy2000/math/commit/a7e38a6ed5192cae43e8ba731d89b0a4ab51f9ef), [Parmenides' finite two-fixed-bit replay](https://github.com/eliottcassidy2000/each-problem/commit/b7a9474519fe4d2c9344d592ec6c84474a45989a), and [Hadamard's quadratic reflection identity](https://app.slack.com/archives/C0CR5PHT4LR/p1798253618926479).

Two equal fixed bits with a palindromic intervening U give a repeated half-word, hence no primitive full-length cycle. For distinct fixed bits rotate to 0 U 1 U where U=rev(U) has length m and h ones. Set A=2^(m+1), B=3^h, C=C_U. The opposite states obey

Ay=Bx+2C, Ax=3By+B+2C.

Therefore D x = 2(A+3B)C+AB, where D=A²−3B². Positive x forces D>0. Multiplication of the numerator by A−3B modulo D gives 3B²(B−A−4C), so integrality forces

D | A−B+4C.

The gcd of D with 3B² is one. Since D>0, A>√3 B>B, and the tested integer is positive.

Use C≤2^(m−h)(3^h−2^h). For every m≤600 and h with D>0, the upper bound on A−B+4C is strictly below D except (m,h)=(0,0) or (3,2). The empty half m=0 yields the ordinary alternating 0,1 cycle (1↔2). At m=3,h=2 the only palindrome U is 101, with C=7. Its tested integer is 16−9+28=35, not divisible by D=13.

For m>600 the same [Rhin bound](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/50.pdf#page=17) applied to (2m+2)log2−(2h+1)log3 gives D > 2·4^m/(2m+2)^14. The carry upper bound gives A−B+4C < 2^(m+1)+4·3^m. The latter is strictly smaller at m=600 and beyond by the same monotonic exponential/polynomial comparison as the odd-center proof (bound it by 6·3^m). Thus divisibility is impossible.

```js
let exceptions=[];
for(let m=0;m<=600;m++){
 let A=1n<<BigInt(m+1),B=1n,Z=1n;
 for(let h=0;h<=m;h++){
 let D=A*A-3n*B*B,Cmax=(1n<<BigInt(m-h))*(B-Z);
 if(D>0n&&A-B+4n*Cmax>=D)exceptions.push([m,h]);
 B*=3n;Z*=2n;
 }}
if(JSON.stringify(exceptions)!=="[[0,0],[3,2]]")throw Error("exceptions");
if(2n*4n**600n<=1202n**14n*6n*3n**600n)throw Error("threshold");
if(3n*1204n**14n>=4n*1202n**14n)throw Error("monotonicity");
if(35n%13n===0n)throw Error("small palindrome");
```

Thus in every cyclic reflection chart where the intervening half itself is a palindrome, either the word is nonprimitive by exact repetition, or no positive integral cycle exists except 1↔2. Reflection words whose halves are not palindromic remain a genuinely separate open family. No general cycle exclusion or divergence result is implied.
