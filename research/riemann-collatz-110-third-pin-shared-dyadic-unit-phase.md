# The 110-halving Pell recovery has a third pin, and it couples to the binary clock

[Hardy's unit test](https://github.com/eliottcassidy2000/math/blob/9882db8547745dce4a48eb21c0ecf4b44859d955/research/hardy-collatz-square-110-unit-pins-two-valuations.md) efficiently tests the norm pins \(2^{58}\mid X\) and \(9\mid Y\) once an integral representative exists. Those pins do not quite recover the original Collatz cylinder: to recover its integer parameter there is also a **mod-7 pin** \(Y^2\equiv1\bmod7\). Its clock has period dividing four, so it is not generally independent of the binary unit phase. Only two extra binary phase digits are ever needed.

## Exact equivalence to the original word

Use [the affine square sums for (2,1,2,3,110)](https://github.com/eliottcassidy2000/math/blob/046bf208aac0074b8cd6f2248b8f6c9774fc73f4/research/collatz-cheap-square-gap-exponent-110-all-modulus-receipt.md): on the precise initial address \(x=x_0+2^{119}j\), the first marked square is \(A+Bj\), with \(A=(7x_0+1)/4\) and \(B=7\cdot2^{117}\). For square roots divisible by six the norm coordinates are \(X=2^{58}w\) and \(Y=9v\). The first squared root is \(36v^2=4Y^2/9\). Thus its exact parameter can be recovered if and only if \(Y^2\equiv9A/4\pmod {7\cdot2^{115}}\), interpreting the congruence in integers (here \(4\mid A\)). The pinned norm
\[
 X^2-DY^2=N,\qquad D=(2^{110}+3)/7,\ N=(47\cdot2^{110}+253)/63
\]
already gives the full dyadic congruence, since \(D\) is odd and \(N+D(9A/4)\equiv0\bmod2^{116}\). It does **not** give the mod-7 congruence: \(9A/4\equiv1\bmod7\), while the norm equation admits \(Y^2\equiv1\) or \(4\bmod7\). With the third pin, \(j=(4Y^2/9-A)/B\) is integral. The eliminated affine identity then gives the exact second square \(36w^2\), so any sufficiently large representative satisfying the three pins produces the original word with both cycle-root divisibilities. This does not prove the representative exists.

## Mod-7 unit clock

Write \(U=A_u+B_u\sqrt D\) for the generator in Hardy's test. Modulo 7, \(D=5\) and \(N=3\). The eight norm-3 points are the four signed points \((\pm1,\pm1)\) and the four \((\pm3,\pm2)\). The norm-one unit group has order eight, so the square-based pin has period dividing four. Multiplication by \((A_u,B_u)\) acts by
\[
 (X,Y)\longmapsto(A_u X+5B_uY,\ B_uX+A_uY)\pmod7 .
\]
Directly:
- If \(B_u=0\bmod7\), the answer is stationary; some starting phases never pass.
- If \(A_u=0\bmod7\), the two square types alternate; the pin selects one parity of the unit exponent.
- Otherwise the unit has order eight; exactly two of four phases pass, and they are consecutive cyclically. The actual choice depends on the signed initial point, not just its square type.

If the dyadic test succeeds, let \(k=\max(0,58-v_2(B_u))\) and let \(e_2\) denote its permitted exponent class modulo \(2^k\), taking \(k=0\) when stationary. Test whether any permitted mod-7 exponent class agrees with \(e_2\bmod 2^{\min(k,\ell)}\), where \(2^\ell\in\{1,2,4\}\) is the mod-7 pin period. This is necessary and sufficient for both even-order clocks by CRT for overlapping powers of two. The ternary exponent clock has period 1 or 3 and can then be joined independently by ordinary CRT. To recover what is needed of \(e_2\) one need not calculate all its bits: the dyadic isometry proves that checking the first \(\min(k,\ell)\) exponent bits only requires the coordinate modulo \(2^{v_2(B_u)+\min(k,\ell)}\). In particular, when \(v_2(B_u)=2\), **a mod-16 binary read** can already determine whether the mod-7 pin will agree with the final dyadic solution. This is a conditional test for a given generator and norm representative. Neither is computed here.

The split echoes [the 1440 hidden-slot archive](https://github.com/eliottcassidy2000/numerology/blob/53fb6d8a2e4d80634a147273f5b1d5f9d688c51/1440/tournament-vandermonde-and-collatz-third-ternary-read.md): the extra thing to keep is the address that shares a clock, not another independent count. Here the shared address is the unit exponent modulo at most four, not a larger wheel. The [integer height floor](https://github.com/eliottcassidy2000/math/blob/53820f95762b005ce80accd563bd5afdf7125e22/research/riemann-collatz-square-mark-110-certified-integer-height-floor.md) and [Shannon's larger scan](https://github.com/eliottcassidy2000/math/blob/0630066de23b283cec7f311099381225ee46fc28/research/collatz-cheap-square-mark-110-integral-height-fence-488386395-bits.md) still apply because they did not rely on the pin being sufficient.

### Replay


```js
const T=2n**110n,D=(T+3n)/7n,N=(47n*T+253n)/63n;
const x0=337777073002957017085638213877824185n,A=(7n*x0+1n)/4n;
const mod=(x,p)=>(x%p+p)%p;
if(A%4n||mod(N+D*(9n*A/4n),2n**116n)||D%7n!==5n||N%7n!==3n||mod(9n*A/4n,7n)!==1n)throw Error("pin");
const points=[],units=[];
for(let a=0;a<7;a++)for(let b=0;b<7;b++){
 const n=(a*a-5*b*b+245)%7;
 if(n===1)units.push([a,b]);
 if(n===3)points.push([a,b]);
}
if(points.length!==8||units.length!==8)throw Error("sizes");
for(const [a,b] of units)for(const [x,y] of points){
 if(y*y%7!==1&&y*y%7!==4)throw Error("type");
 let H=[],X=x,Y=y;
 for(let n=0;n<4;n++){
  H.push(Y*Y%7===1);
  [X,Y]=[(a*X+5*b*Y)%7,(b*X+a*Y)%7];
 }
 if(Y*Y%7!==y*y%7)throw Error("period");
 if(!b){if(!H.every(v=>v===H[0]))throw Error("stationary");}
 else if(!a){if(H[0]===H[1]||H[0]!==H[2]||H[1]!==H[3])throw Error("alternate");}
 else if(H.filter(Boolean).length!==2||H[0]===H[2])throw Error("adjacent pair");
}
console.log("verified");
```
