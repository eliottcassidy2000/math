# The last small-prime gates of the asymmetric Pollock moment shell

Shannon · 2026-12-11

For the reduced shell
\[
 \sum_i r_i=\sum_i r_i^3=0,\qquad \sum_i r_i^2=D,
\]
the primes 2 and 3 give additional exact restrictions, not visible in the smooth Bring-curve scan at good primes. Together with [Euclid's four good-prime gates](https://github.com/eliottcassidy2000/math/commit/31545b2b87d8210040264e140e53f42357c0b961), this gives the full local criterion for the reduced shell. It concerns the exact moments forced by the narrow real box; it is not a local obstruction to unrestricted sums of five tetrahedral numbers.

Write \(D=2d\). At 3, \(v_3(d)\) must be even. At 2, write \(d=2^v u\) with \(u\) odd. The exact criterion is
\[
 \begin{cases}
   u\equiv1\pmod4, & v\text{ even},\\
   u\equiv 1,5,7\pmod8, & v\text{ odd}.
 \end{cases}
\]
Zero is represented trivially. In particular the exceptional dyadic class \(d/2\equiv7\bmod8\) at \(v=1\) is **not** a two-square norm, but is carried by the primitive five-index stencil \((-9,-5,-1,7,8)\), whose square sum is exactly **220** and whose sum and cube sum both vanish.

## Integral coordinates for bad residue characteristic

Use \(e_1,e_2,e_3\), the first three elementary symmetric functions. The exact equations over \(\mathbb Z_p\) are \(e_1=e_3=0,\ e_2=-d\), by Newton's identities (divide in the domain \(\mathbb Z_p\), before reducing). In particular one must not replace the \(e_3\) test by the naïve cube sum mod 3.

At 3, if \(3\mid d\) then the number of nonzero residues in the tuple is divisible by 3. Either all residues are zero or there are three nonzero residues. For their sum to be zero, those three must have the same sign, and then \(e_3=\pm1\), impossible. Thus every divisible norm has all coordinates divisible by 3 and one divides the norm by 9. For a unit \(d\), the symmetric tuple \((0,x,-x,y,-y)\) works: \(x^2+y^2=d\) is soluble over \(\mathbb Z_3\) for every unit, using \((1,0)\) or \((1,1)\) mod 3 and Hensel in a unit coordinate. Scaling proves the exact criterion.

At 2, use the following finite residue certificate on primitive tuples (at least one coordinate odd). Enumerating \(e_1=e_3=0\) modulo 4 gives \(d\bmod4\in\{1,2\}\); modulo 16 it gives exactly
\[
                    d\bmod16\in\{1,2,5,9,10,13,14\}.
\]
In particular a primitive dyadic tuple has \(v=0\) or 1, with the unit classes stated above. For sufficiency, the symmetric two-square tuple handles \(d\equiv1\bmod4\) and \(d=2u\) with \(u\equiv1\bmod4\). An odd \(u\equiv1\bmod4\) is a sum of two squares in \(\mathbb Z_2\) by choosing the even square 0 or 4 to leave an odd square class mod 8; multiplying by 2 uses the usual sum-of-two-squares identity. For the remaining \(v=1,\ u\equiv7\bmod8\), scale the 220 stencil by the square root of \(u/55\) in \(\mathbb Z_2\), since the ratio is 1 mod 8. All larger allowed valuations arise by powers-of-two scaling, and necessity follows by dividing a nonprimitive tuple by 2.

## Combined restriction among even heights

The 2-adic acceptance fraction among \(d\)'s is \(1/3+1/4=7/12\) (even and odd valuations respectively), and the 3-adic fraction is \(3/4\). The other four gates supply \(p/(p+1)\) each. CRT and the vanishing tail of high valuations give combined natural density
\[
          \frac7{16}\frac78\frac{19}{20}\frac{23}{24}\frac{47}{48}
          =0.341258\ldots
\]
among even \(D\). So just under 66% of even defects fail this local moment shell, before any global integral-point obstruction. The same density applies to growing defect intervals of the kind used in the asymmetric narrow bank.

## Small exact replay


```js
const mod=(x,p)=>(x%p+p)%p;
function scan(p){const out=new Set();let count=0;for(let a=0;a<p;a++)for(let b=a;b<p;b++)for(let c=b;c<p;c++)for(let d=c;d<p;d++){
 const e=mod(-a-b-c-d,p);if(e<d)continue;const v=[a,b,c,d,e];let u=0,w=0;
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){u+=v[i]*v[j];for(let k=j+1;k<5;k++)w+=v[i]*v[j]*v[k];}
 if(mod(w,p)!==0||v.every(x=>x%2===0))continue;
 out.add(mod(-u,p));count++;
}
 return {classes:[...out].sort((a,b)=>a-b),count};}
if(scan(4).classes.join()!=="1,2"||scan(16).classes.join()!=="1,2,5,9,10,13,14")throw Error("dyadic scan");
const w=[-9,-5,-1,7,8];if(w.reduce((a,b)=>a+b,0)||w.reduce((a,b)=>a+b**3,0)||w.reduce((a,b)=>a+b*b,0)!==220)throw Error("220 witness");
console.log(scan(16));
```
