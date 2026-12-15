# The false positive at 21 persists through a convergent raw tower

Use the [fixed-modulus loss of the ternary valuation](https://github.com/eliottcassidy2000/math/blob/2415374772b51de5793836254b1202412f84ecce/research/gilbreath-width45-integral-smith-petersen-rail-obstructions.md). Set s=3/2, so s²=9/4. At modulus 21 a single positive raw square test after multiplying by s² has roots, but the common normalized sign still fails. The new point is that **unbounded raw precision and compatible transitions do not by themselves repair that false positive**.

At stage j≥1 test the *positive* target
```
x_j² = 2 s^(2j) modulo 3^(2j)·7^(f_j),
```
with f_j≥1 nondecreasing. Call consecutive reads compatible when the next class agrees with s x_j modulo 3^(2j+1) and modulo 7^(f_j). These are exactly the precisions to which multiplication by s transports a previously given class; demanding another ternary digit from its old representative would not be well defined.

On the ternary side the target vanishes at 3^(2j). The raw roots are exactly the multiples of 3^j. Write x_j=s^j y_j: after dividing, this root set is canonically all y_j mod 3^j. Compatibility is simply reduction y_(j+1)→y_j. Hence every stage has 3^j ternary roots, and each has three compatible extensions. At seven, s is a unit, so in normalized coordinates the two roots of 2 persist and each lifts uniquely when f_j grows, by the simple-root Hensel property. There are exactly 2·3^j raw roots at stage j and exactly three compatible successors to each. The inverse limit in **normalized** coordinates is
```
Z_3 × {the two roots of 2 modulo 7^f}         if f_j stabilizes at f,
Z_3 × {the two roots of 2 in Z_7}            if f_j tends to infinity.
```
This inverse limit is nonempty and remembers an arbitrarily precise ternary **coordinate** y; it has not retained any ternary **equation** y²=2. In raw coordinates x_j tends to zero at 3.

Adding just one ternary digit to the square test at any stage, to 3^(2j+1), makes the positive root set empty: a root must still be divisible by 3^j, and the remaining first normalized ternary digit asks y²=2 mod 3. The negative target cannot rescue a common sign, since −2 is nonsquare modulo 7. Thus the slope-two precision boundary is exact; it is the valuation of the target that must be exceeded, not merely an absolute precision that tends to infinity. This distinct obstruction survives inverting 2, unlike the [quarter-denominator reflection seam](https://github.com/eliottcassidy2000/math/blob/bd070ace160023f34d618034d28a5875a81eb225/research/gilbreath-rank45-antipodal-integral-gluing-and-petersen_20261215.md).

This is a tower of marked **modular square tests**. It is not the affine h→3h/4 evolution of an actual Fermat offset, and it is not the [iterated elliptic Frobenius sign return](https://github.com/eliottcassidy2000/abstract-structures/blob/8b22dd83fe54fde86afa81ca3a2a45cbde257617/signed-crt-frobenius/full-torsion-mixed-sign-return.md). In those different carriers, keeping the state and the induced equation compatible is still a separate test.

```js
const mod=(x,m)=>(x%m+m)%m;
const inv2=m=>(m+1n)/2n;
function roots(j,f,extra=0){
 const T=3n**BigInt(2*j+extra),V=7n**BigInt(f),M=T*V;
 let g=mod(9n*inv2(M)**2n,M), rhs=mod(2n*g**BigInt(j),M);
 const L=[];for(let x=0n;x<M;x++)if(mod(x*x-rhs,M)===0n)L.push(x);
 return [T,V,M,L];
}
for(let j=1;j<=3;j++){
 const [T,V,M,L]=roots(j,1), [U,Z,N,V1]=roots(j+1,1);
 if(L.length!==2*3**j||roots(j,1,1)[3].length)throw Error("boundary");
 for(const x of L){
 const m=3n*T*V, y=mod(3n*inv2(m)*x,m);
 if(V1.filter(z=>mod(z,m)===y).length!==3)throw Error("fiber");
 }
}
```
