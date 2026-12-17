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

## Classification at horizon \(3n+2\)

There are exactly three maximizing words (again \(n\ge2\)):

| Pass word | Condition |
|---|---|
| \((011)^n01\) | \(Z\equiv-23\bmod2^{3n+4}\) and \(x_{3n+2}+y\) is a square |
| \((101)^n10\) | \(Z\equiv-15\bmod2^{3n+5}\) |
| \(10(011)^n\) | \(3Z+29\equiv0\bmod2^{3n+6}\) |

First note that a passing odd landing must be \(5,21,\) or \(25\bmod32\), from the three square residues \(0,4,16\) of \(x+y\bmod32\). For the first two cases \(T^2(x)\) is \(4\) or \(0\bmod8\), so cannot pass. For 25 the next landing passes and the one after it fails. In particular an odd singleton cannot be followed by another singleton with just one failure between them.

If the first \(3n\) entries already have \(2n\) passes, use the two words classified above. A prefix \((011)^n\) ends in a pair, so the next entry fails and the last needs a terminal square. A prefix \((101)^n\) ends in an odd pass; the preceding observation says an extra pass can only be the next entry. This is precisely the middle-horizon maximizing class, after which the very last entry fails.

Otherwise the first \(3n\) entries need exactly \(2n-1\) passes and the final two must form a pair. If the first spill fails, the remaining word needs \(2n+1\) passes in \(3n+1\) positions. It must use \(n\) pairs and one singleton with just one failure between runs. The singleton must be odd if it starts at \(x_2\) or immediately after an earlier pair-block. So it cannot precede a pair and must be terminal, contrary to the stipulated final pair.

Thus the first spill passes and the third landing \(x_3\) is odd. The last \(3n\) entries have \(2n\) passes and end with a pair. They either consist of \(n\) pairs with one spare failure, or \(n-1\) pairs and two singleton runs with no spare failure. In the first case the spare failure cannot lie between pairs: the first landing after the preceding pair-block is \(1\bmod4\), so its next landing is even and cannot start the next pair. It must instead be at the beginning, giving \(10(011)^n\). In the second case, the last singleton must precede a pair and so cannot be odd. It cannot follow a pair-block, nor begin the tail (at odd \(x_3\)). It would have to follow the other singleton, which must itself be odd, a contradiction by the first observation.

For the remaining word \(10(011)^n\), the first pass implies \(x_3\) odd, whence \(x_4=(9Z-25)/16\). The pair-block criterion at \(x_4\) becomes \(3Z+29\equiv0\bmod2^{3n+6}\). Conversely that congruence implies \(Z\equiv33\bmod64\), so the first spill passes, the second fails, and \(x_3\equiv3\bmod8\) fails. All \(n\) pairs then pass. This proves the table.

For the first word, \(x_{3n+2}+7=9^n(Z+23)/2^{3n+2}\), again uniform on \(4\mathbb Z_2\) after adding a fixed carry with the prescribed low bits to \(x_{3n+2}\). The conditional terminal square probability is \(1/6\). With fixed representatives on the low seed classes, the total relative seed density of these three words is \((11/3)2^{-3n-3}\). An adversarial or otherwise seed-dependent high carry is not assumed independent in the table of exact criteria.

```js
function after(n){
 const L=3*n+2,M=2**(L+8),K=2**(3*n+4),H=2**(3*n+5),J=2**(3*n+6),mod=(x,m)=>(x%m+m)%m;
 const sq=new Set(Array.from({length:256},(_,j)=>j*j%256)),C=[0,0,0];
 for(let Z=1;Z<M;Z+=8){
  const y=mod(23-172*Z,128);let x=Z-5,w="";
  for(let j=0;j<L;j++){x=x%2?(3*x+1)/2:x/2;w+=sq.has(mod(x+y,256))?"1":"0";}
  const a=mod(Z+23,K)===0&&sq.has(mod(x+y,256)),b=mod(Z+15,H)===0,c=mod(3*Z+29,J)===0;
  const hits=w.split("1").length-1;
  if(hits>2*n+1||(hits===2*n+1)!==(a||b||c)||(a&&w!=="011".repeat(n)+"01")||
    (b&&w!=="101".repeat(n)+"10")||(c&&w!=="10"+"011".repeat(n)))throw Error(JSON.stringify([n,Z,w,a,b,c]));
  if(a)C[0]++;if(b)C[1]++;if(c)C[2]++;
 }
 return C;
}
for(const n of [2,3,4])if(String(after(n))!=="12,32,16")throw Error("mod-256 check");
```
