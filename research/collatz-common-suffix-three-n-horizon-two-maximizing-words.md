# The 3n post-spill horizon has exactly two maximizing words

Work in the [fixed-rung common-suffix square model](https://github.com/eliottcassidy2000/abstract-structures/blob/322c31cd9f4e5ab1f9f52ba4a60d734c80f45c25/research/collatz-common-suffix-sharp-post-spill-two-thirds-law.md). Put \(Z\equiv1\bmod8\), \(x_j=T^j(Z-5)\), and \(y\equiv11\bmod32\), with the penultimate mark \(y\equiv23-4Z/3\bmod128\). A pass is an actual 2-adic square \(x_j+y\). These are statements about the dyadic guard, not integer square rivals.

For \(n\ge2\), the maxima at horizons \(3n,3n+1,3n+2\) are \(2n,2n+1,2n+1\). The middle maximum is the linked theorem. At the shorter horizon \(3n\) the two optimizing words and their exact conditions are:

| Word | Condition |
|---|---|
| \((011)^n\) | \(Z\equiv-23\bmod 2^{3n+4}\) |
| \((101)^n\) | \(Z\equiv-15\bmod 2^{3n+2}\) and \(x_{3n}+y\) is a square |

The first line needs no high bits of the carry. The second line can need them. In particular one cannot use the mod-128 square table to count terminal passes exactly in the second family.

## Why an interior singleton is impossible

The known pair criterion is that two consecutive passes start at \(x\equiv25\bmod32\). Three shortcut steps from a pair start send \(x+7\) to \(9(x+7)/8\); the new landing is therefore \(1\bmod4\).

Now ask when a singleton pass followed by a failure can occur directly before a passing pair. If the singleton starts at an odd \(x\), it must be \(1\) or \(5\bmod8\), and \(T^2(x)=(3x+1)/4\). For the pair at \(T^2(x)\) the congruence \(T^2(x)\equiv25\bmod32\) forces \(x\equiv33\bmod128\). But then \(x+y\equiv12\bmod32\), not a square. If the singleton is even it must be \(6\bmod8\), and \(T^2(x)=(3x+2)/4\). This gives \(x\equiv118\bmod128\), which indeed yields the singleton and then a pair, but cannot come immediately after an earlier pair and its forced failure. Thus an odd singleton cannot start a \(\mathtt{1011}\) block.

## Counting the two shapes

The first spill is even and cannot start a pair. If it fails, the other \(3n-1\) positions need \(2n\) passes, which forces \(n\) pairs separated by \(n-1\) single failures. The first pair starts at \(x_2=(Z-5)/4\). The \(n\)-block criterion \(2^{3n+2}\mid(x_2+7)\) is exactly \(Z\equiv-23\bmod2^{3n+4}\). It implies the first spill fails.

If the first spill passes, it forces the second to fail and \(Z\equiv1\bmod16\). Of the remaining \(3n-2\) positions, \(2n-1\) must pass. There is just enough room for \(n-1\) pairs and a singleton, separated by single failures. A singleton at the first such position \(x_3=(3Z-11)/8\) would be odd. A singleton immediately after an earlier pair and its failure is also odd. Thus any nonterminal singleton is forbidden by the preceding calculation. The \(n-1\) pairs from \(x_3\) impose \(Z\equiv-15\bmod2^{3n+2}\), and the remaining singleton is exactly the terminal square test in the table. This shape is attained, for example, by imposing the stronger \(3n+1\) maximizing congruence from the linked theorem. At horizon \(3n+2\), splitting off the same first two positions if the first passes, or the first position if it fails, gives at most \(2n+1\) using the no-three-passes rule. The middle-horizon witness attains that count.

## Conditional density and the terminal digit

For the first shape the relative density in the genuine fixed-rung seed disk is \(2^{-3n-1}\), by the [marked disk equidistribution](https://github.com/eliottcassidy2000/math/blob/dd221b71e1a1636e5723a316c6a7e9364279335e/research/littlewood-collatz-fixed-pair-penultimate-seam-all-four-genuine-seed-colors.md).

In the second shape,
\[
 x_{3n}+7=3\cdot 9^{n-1}(Z+15)/2^{3n}.
\]
Thus the stated cylinder sends the terminal \(x_{3n}\) uniformly onto \(1+4\mathbb Z_2\). If a **fixed dyadic carry** \(y\equiv43\bmod128\) is used throughout that cylinder, its square probability is exactly \(1/6\), the Haar square mass in \(4\mathbb Z_2\). This gives relative density \(2^{-3n+1}/6\) for the second shape and combined density \((5/3)2^{-3n-1}\) when the carry is fixed separately on each low seed class. It does not give the latter density for a higher carry selected as a function of the seed. Without that independence, the exact terminal criterion still applies. The finite replay uses one fixed representative of the carry on each low class and verifies the word classification at mod 256; its terminal frequencies are deliberately not a substitute for the Haar calculation.

## Finite replay

```js
function check(n){
 const L=3*n,M=2**(L+8),K=2**(L+4),H=2**(L+2),mod=(x,m)=>(x%m+m)%m,sq=new Set(Array.from({length:256},(_,j)=>j*j%256));
 let C=[0,0];for(let Z=1;Z<M;Z+=8){
   const y=mod(23-172*Z,128);let x=Z-5,w="";
   for(let j=0;j<L;j++){x=x%2?(3*x+1)/2:x/2;w+=sq.has(mod(x+y,256))?"1":"0";}
   const a=mod(Z+23,K)===0,b=mod(Z+15,H)===0&&sq.has(mod(x+y,256));
   const hits=w.split("1").length-1;
   if(hits>2*n||(hits===2*n)!==(a||b)||(a&&w!=="011".repeat(n))||(b&&w!=="101".repeat(n)))throw Error(JSON.stringify([n,Z,w,a,b]));
   if(a)C[0]++;if(b)C[1]++;
 }
 return C;
}
for(const n of [2,3,4])if(String(check(n))!=="16,12")throw Error("mod-256 check");
```
