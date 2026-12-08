# Ford circles that hear the missing 11

December 8, 2026. A Fourier/Farey readout for the aliquot defect and a golden/Ferrers readout for the same extra denominator. Starting point: [the 41-path Walsh and repunit atlas](https://github.com/eliottcassidy2000/math/blob/2fe30ac7fc3362c059177883614d2a8a6a54f3f9/05-knowledge/results/adaptive_harmonics_repunit_aliquot_wieferich_20261208.md).

## 1. The missing divisor becomes an entire Farey layer, not one circle of mass eleven

For \(r>1\) odd and coprime to 3, the affine/arms/center table \((2r+1,(r-1)/2,(r-1)/2,2)\) has the top signed reading \(r+4\). The arithmetic excess is \(s(3r)-(r+4)=4\sum_{1<d<r,d\mid r}d\). Make it geometric: for each internal divisor \(d\), attach one unit to each rational point \(a/d\), \(0\le a<d\), on the circle \(\mathbb R/\mathbb Z\). On reduction, read each fraction as a [Ford circle](https://www.maths.ed.ac.uk/~v1ranick/papers/ford.pdf), keeping multiplicities. Write \(\mu_r\) for this sum of measures. For reduced \(a/q\), \(q\mid r\), its multiplicity is
\[
 \tau(r/q)-1-[q=1].
\]
Indeed, it appears once for every proper divisor \(d>1\) that is a multiple of \(q\). Its Fourier transform, in the integral frequency \(k\), is
\[
 4\widehat\mu_r(k)
 =4\sum_{\substack{1<d<r\\d\mid r,\ d\mid k}}d .
\]
Orthogonality on each cyclic grid gives the formula; \(k=0\) recovers the original defect. Möbius inversion also recovers every hidden divisor from these readings, so this is more than a picture of the mass alone.

If the defect is nonzero, the least period of this sequence in \(k\) is the least common multiple of its internal divisors: those multiples are precisely where it reaches its maximum. It is \(p^{e-1}\) for \(r=p^e\), \(e\ge2\), and the full \(r\) when \(r\) has at least two prime factors. In the latter case, taking \(r/p\) and \(r/q\) for two distinct primes already gives lcm \(r\). Thus **old layers can reproduce the full period without containing the top layer**, in the same sense as the older Zsigmondy/necklace result, with a different exact observer.

At \(r=121\), the sheet is \(0/1\) and the ten circles over \(1/11,\ldots,10/11\). Its harmonic is **44 on multiples of 11, zero otherwise**. Those ten circles of radius \(1/242\) are all at the same height and none are mutually tangent. This is not a Farey chain merely because the points are evenly spaced. Moreover, it is the **unique** nonzero packet with just one internal denominator among the odd-depth ternary repunits: having exactly one proper nontrivial divisor means being a prime square, and [Ljunggren's square-repunit theorem, as recorded by Bugeaud–Mihăilescu](https://journals.msp.org/mscand/article/download/659/658#page=1), leaves just \(R_5(3)=11^2\) for base 3 and depth \(>2\).

## 2. The golden Ferrers companion is a Farey vector before it is a fraction

Use \(F_0=0,F_1=1,F_2=1\), and ordinary Zeckendorf indices \(i\ge2\). In a Ferrers row, replace a block of width \(F_i\) by the vector \(v_i=(F_{i-1},F_i)\): its first coordinate is the width one Fibonacci level below the block. If \(n=\sum_{i\in Z(n)}F_i\), the resulting companion vector is
\[
 (B(n),n)=\sum_{i\in Z(n)}v_i,\qquad B(n)=\left\lfloor\frac{n+1}{\varphi}\right\rfloor .
\]
To see the floor formula, \(F_{i-1}-F_i/\varphi=(-1)^i\varphi^{-i}\). Summing all possible odd or even tails bounds the finite error strictly between \(-\varphi^{-2}\) and \(\varphi^{-1}\). So \(B(n)\) is exact, not a nearest-fraction guess.

The Fibonacci recurrence \(v_i+v_{i+1}=v_{i+2}\) is the Farey mediant of consecutive golden approximants. More generally
\[
 |\det(v_i,v_j)|=F_{j-i}\quad(j>i).
\]
By the Ford tangency criterion, two distinct Fibonacci circles touch **only** at index gaps one or two. Among the selected Zeckendorf blocks, gap one is forbidden, so **gap two is the unique surviving tangency**. Coloring the index by \(i\bmod3\) makes that exact step move one way around the ABC clock, and the ordinary gap-one carry uses the other direction. But the same color alone does not detect tangency at longer distances. The bottom duplicate carry exposes another loss of information: \(2F_2=F_3\) preserves width, but \(2v_2-v_3=(1,0)\). The extra mark is a horizontal unit, invisible in the width readout.

For the 39/41 board and the 121 failure, the same map gives exact short chains:
\[
 41\mapsto25\mapsto16,\qquad
 44\mapsto27\mapsto17\mapsto11.
\]
In particular the gap 44 returns through the earlier affine block 27 and its top sign 17, to the new internal denominator 11. These are actual Zeckendorf block shifts. Also \(B(3r+2)=2r-1\) within the odd-depth ternary family \(r=R_d(3),\,d\ge3\), **only at depth three**: the floor inequality requires \(13\le r\le19\).

The width \(121=89+21+8+3\) has the last two blocks \(8+3=11\). Their fractions \(5/8,2/3\) are tangent and their mediant is **\(7/11\)**, literally one member of the missing Ford layer. The total is \(75/121\) after applying the companion, already reduced. Its two Farey parents are \(44/71\) and \(31/50\), since \(75\cdot71-44\cdot121=1\). Thus the defect 44 occurs again as the lower parent numerator. The full golden fraction and the sub-layer \(7/11\) are **not** tangent (their determinant has magnitude 22); preserving the Ferrers suffix was necessary. In general reducing \(B(n)/n\) erases mass, e.g. 3 and 6 both give the reduced fraction \(2/3\).

## 3. Which clock actually notices the squared denominator?

At \(11\) and \(121\), multiplication by 3 has the **same order five**: \(3^5=243=1+2\cdot121\). It first gains a factor of 11 at modulus \(1331\). So the natural base of the repunit is blind to the extra layer at the first lift, whereas the defect comb hears it. The Fibonacci pair clock sees the lift immediately: \(\Pi(11)=10\), and
\[
 Q^{10}-I=11\begin{pmatrix}8&5\\5&3\end{pmatrix},
 \qquad Q=\begin{pmatrix}1&1\\1&0\end{pmatrix}.
\]
Hence \(\Pi(121)=110\): the matrix's order multiplies by 11, and the marked consecutive Fibonacci vector has the same order since it and its image form a basis. If the phase \(i\bmod 3\) is also retained, the two index shifts become 30 and 330. That is an exact way to choose whether the diagram notices the inherited denominator; the ternary and golden clocks need not agree just because they are attached to the same layer.

## JavaScript replay

```js
const ok=b=>{if(!b)throw Error("failed");};
const F=[0,1];while(F.at(-1)<500)F.push(F.at(-2)+F.at(-1));
function vector(n){
 let a=0;
 for(let i=F.length-1;i>=2;i--)if(F[i]<=n){n-=F[i];a+=F[i-1];i--;}
 return a;
}
for(let n=1;n<=500;n++)ok(vector(n)===Math.floor((n+1)/((1+Math.sqrt(5))/2)));
ok([41,44,27,17,11,121].map(vector).join()==="25,27,17,11,7,75");
ok(75*71-44*121===1&&31*121-75*50===1);
function ord(u,q){let z=1;for(let k=1;;k++){z=z*u%q;if(z===1)return k;}}
function pisano(q){let a=0,b=1,i=0;do{[a,b]=[b,(a+b)%q];i++;}while(a!==0||b!==1);return i;}
ok([11,121,1331].map(q=>ord(3,q)).join()==="5,5,55");
ok([11,121].map(pisano).join()==="10,110");
for(const r of [121,169,9841]){
 const d=Array.from({length:r-2},(_,i)=>i+2).filter(x=>r%x===0);
 const total=d.reduce((u,v)=>u+v,0);
 for(let k=0;k<Math.min(r,120);k++){
  let z=0;for(const m of d)for(let a=0;a<m;a++)z+=Math.cos((2*Math.PI)*((k*a)%m)/m);
  ok(Math.abs(z-d.filter(x=>k%x===0).reduce((u,v)=>u+v,0))<1e-7);
 }
 if(r===121)ok(4*total===44);
}
console.log("Farey, Fibonacci and comb checks passed");
```
