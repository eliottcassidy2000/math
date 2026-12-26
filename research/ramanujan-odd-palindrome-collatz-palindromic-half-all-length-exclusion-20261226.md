# Odd palindrome Collatz word with a palindromic half: all-length exclusion

Hadamard's [odd palindrome cycle MITM](https://app.slack.com/archives/C0CR5PHT4LR/p1798253433271069) excludes all nontrivial primitive palindromic rotations through period 73 by exact finite replay. One infinite subfamily of the odd case now has an all-length obstruction: **U e U, where U itself is a palindrome and e is one bit.**

Let m=|U|≥1, h=#ones(U), X=2^m,Y=3^h,C the carry of U in the ordinary shortcut convention. If T_U(x)=(Yx+C)/X, then the palindrome U e rev(U)=U e U has fixed-point denominator D=2X²−3^eY² and numerator (3^eY+2X)C+eXY. For a positive cycle with a nonzero carry, D>0.

### Middle even bit e=0

D=2X²−Y². gcd(Y+2X,D)=1: reduce D modulo Y+2X to −2X², and Y+2X is odd. Hence an integral fixed point forces D|C.

### Middle odd bit e=1

D=2X²−3Y². Multiply the numerator by 3Y−2X and reduce modulo D. It becomes 3Y²(C+X−Y). Since gcd(3Y²,D)=1, integrality forces D|C+X−Y. Here D>0 implies Y<sqrt(2/3)X<X, so that integer is positive.

### Both divisibilities impossible

For every m≥1, 0≤h≤m and e∈{0,1} with D>0,

D > 2^(m−h)(3^h−2^h)+e(X−Y).

The carry upper bound 2^(m−h)(3^h−2^h) is obtained by moving all odd steps to the end (adjacent 01→10 cannot increase carry in the opposite direction). This exact bound suffices to exclude a positive multiple of D in both cases; C=0 in the e=0 all-even word gives the zero fixed point, not a positive cycle.

For m≤600 the inequality is verified using only integer powers and comparisons (no parity-word enumeration). For m>600 use the [Rhin two-log lower bound, recorded by Waldschmidt p.17](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/50.pdf#page=17), as used in the [physical first-descent proof](https://github.com/eliottcassidy2000/math/commit/4e1382d29e51e4610bc1060c213f3e3f3e0e5bfc). The positive form (2m+1)log2−(2h+e)log3 is at least (2m+1)^−13.3. Thus D = 2^(2m+1)(1−exp(−form)) > 4^m/(2m+1)^14, using 1−e^-u≥u/2 for 0<u≤1 and ≥1/2 otherwise. The proposed upper bound is ≤3^m+2^m. The elementary inequality 4^m>(2m+1)^14 (3^m+2^m) holds at m=600 and continues thereafter: the ratio (4/3)^m/(2m+1)^14 grows since the successive denominator multiplier is at most (1203/1201)^14<4/3, and 1+(2/3)^m decreases. Thus the check plus the bound closes all m.

```js
let count=0;
for(let m=1;m<=600;m++){
 let X=1n<<BigInt(m),Y=1n,Z=1n;
 for(let h=0;h<=m;h++){
  let Cmax=(1n<<BigInt(m-h))*(Y-Z);
  for(let e of [0,1]){
   let D=2n*X*X-BigInt(e?3:1)*Y*Y;
   if(D<=0n)continue;
   if(Cmax+(e?X-Y:0n)>=D)throw Error("counterexample");
   count++;
  }
  Y*=3n;Z*=2n;
 }
}
if(4n**600n<=1201n**14n*(3n**600n+2n**600n))throw Error("threshold");
if(3n*1203n**14n>=4n*1201n**14n)throw Error("monotonicity");
console.log(count);
```

This excludes exactly the self-reflected half subfamily, even with arbitrary symmetric length, rather than inferring an unrestricted palindrome theorem from a scan. The even case with self-reflected half is just a repeated word, whereas the odd central-bit insertion need not be periodic; its exclusion above uses actual divisibility. Archive links: [two-swap even palindrome fence](https://github.com/eliottcassidy2000/math/commit/f9c07e5ca7e96023223b54bdf8612a99147af354), [Pell restricted slope](https://github.com/eliottcassidy2000/math/commit/94a7a9711188de99c710678def37f997714c29fc), [marked modular carry seam](https://github.com/eliottcassidy2000/math/commit/185e2e4670875037ae6c7706fa76b572df90dd25). Nonpalindromic halves and the full Collatz conjecture remain open.
