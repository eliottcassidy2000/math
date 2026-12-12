# The elliptic scalar distinguishes the ternary Frobenius return chambers

**Proved.** Take a rational 3-adic scalar j and ask whether it is the Legendre j-invariant of a cross ratio in a finite unramified extension of Q_3 with reduction −1. The admissible j and the minimum unramified degree are as follows. First one needs Y=(j−1728)/3^6 integral.

| Condition on Y | Least unramified degree |
|---|---:|
| Y≡1 mod 3 | 3 |
| Y≡−1 mod 3 | 2 |
| Y is divisible by 9 and K=Y/9 is a square in Q_3, including zero | 1 |
| Y is divisible by 9 and K has even valuation and nonsquare unit part | 2 |
| All other cases | No unramified lift |

In the two unit chambers Frobenius acts on the six labelled cross ratios as a 3-cycle or a transposition, respectively, in the anharmonic group. In the last nontrivial chamber (Y divisible by 9 and K of odd valuation) a ramified quadratic extension instead suffices. The 3-cycle chamber gives the exact image of the semilinear return, not just its minimum field degree or the number of lifts. This concerns the Legendre four-point coefficient model, with no claim about the conductor of the original lattice or an absolute shtuka.

This follows from putting [Fermat's semilinear return](https://github.com/eliottcassidy2000/math/commit/8d5044044a53883bbdf2f898047ba60b94741e62) beside the [sharp invariant for the unordered disk](https://github.com/eliottcassidy2000/math/commit/60011fd6ffd49368869a7f80da94760208ee99ad). [The classical quotient](https://academic.oup.com/imrn/article/2021/7/5542/5618800) supplies the Legendre expression. Weil's comparison of ramified fixed points and unramified semilinear returns motivates separating exact images rather than only counting finite-level solutions.

## Unit chambers

Set r=(λ+1)/(3(λ−1)); the condition λ≡−1 ensures r is integral in an unramified extension, and each integral r gives such a λ. The centered Legendre formula is
\[
Y=H(r)=\frac{64(r^3-r)^2}{(1-9r^2)^2}.
\]
Indeed, set z=(3r)² in j−1728=64z(z−9)²/(1−z)². The two anharmonic generators λ↦1/λ and λ↦1/(1−λ) act by
\[
r\longmapsto -r,\qquad r\longmapsto \frac{r-1}{1+3r}.
\]
Modulo 3 this is the faithful affine action r↦±r+c (c∈F_3), and H reduces to (r³−r)².

For either nonzero residue of Y there are six distinct residue roots over the algebraic closure: resolve r³−r=s for the two square roots s of Y mod 3. The derivative of (r³−r)² at each root is −2s≠0. Consequently each residue root lifts uniquely to any prescribed rational Y in that chamber over its own unramified field. Conversely any integral lift must start at one of those residues.

* If Y≡1 then s=±1. Frobenius sends r to r+s and has order 3 on each residue root. On the residues with s=−1 it agrees with λ↦1/(1−λ), and uniqueness of the lift gives the exact semilinear equation, not only a congruence. On the other three it gives the inverse action.
* If Y≡−1 then s²=−1 and Frobenius sends s to −s. Thus r↦r+s↦r, with neither step fixed. In anharmonic coordinates this is a reflection: c=2r+s is fixed by Frobenius, so r+s=−r+c. The affine action on the six roots is free (a nonidentity affine map can only fix an F_3 point, if it fixes anything). Uniqueness again lifts this reflection exactly.

This identifies the scalar image of the 3-cycle twist as the whole ball 1728+3^6+3^7 Z_3. The unit transposition ball is 1728−3^6+3^7 Z_3. In particular both are separated from the previous rational disk already at the seventh ternary digit, despite all three cases sharing the reduction of λ.

## Central chamber

If Y≡0 the residue r lies in F_3. Translate by an anharmonic element to r≡0 and put x=r/3. This normalization works in any unramified field, and then
\[
K=Y/9=F(x^2),\qquad F(T)=\frac{64T(1-9T)^2}{(1-81T)^2}.
\]
In particular 9 divides Y. Over every unramified coefficient ring, F(T) is a bijective isometry: its divided difference is a unit, and F(T)≡T mod 3, so each digit lifts uniquely. The unique inverse T of a rational K is itself rational. Moreover F(T)/T is an actual unit square for T≠0, since it is [8(1−9T)/(1−81T)]². Thus the square class of T equals that of K. Solving x²=T now gives the three alternatives: rational, unramified quadratic (even valuation, nonsquare unit), or ramified quadratic (odd valuation). In the middle case Frobenius gives x↦−x, again a reflection, but its congruence depth is invisible in the unit-chamber test. At K=0 the normalized point x=0 has a stabilizer and is rational.

## Exact replay

For every unit Y mod 81 the following function body enumerates all residue roots in degrees one, two, and three. It then tests all candidate successive coefficient digits through mod 81. There are 17,496 explicit digit trial lifts, with exactly one accepted digit per surviving residue at each step. The central chamber is exact by the square-class calculation.

```js

const mmod=(x,m)=>((x%m)+m)%m;
const assert=x=>{if(!x)throw Error("check failed")};
function ring(f,m){
 const rel=f===1?[0]:f===2?[-1,0]:[1,1,0];
 const make=x=>Array.from({length:f},(_,i)=>i===0?mmod(x,m):0);
 const add=(a,b)=>a.map((v,i)=>mmod(v+b[i],m));
 const sc=(a,b)=>a.map(v=>mmod(v*b,m));
 const sub=(a,b)=>add(a,sc(b,-1));
 function mul(a,b){
  const z=Array(2*f-1).fill(0);
  for(let i=0;i<f;i++)for(let j=0;j<f;j++)z[i+j]+=a[i]*b[j];
  for(let i=2*f-2;i>=f;i--)for(let j=0;j<f;j++)z[i-f+j]+=z[i]*rel[j];
  return z.slice(0,f).map(v=>mmod(v,m));
 }
 const sq=a=>mul(a,a), zero=a=>a.every(v=>v===0);
 const G=(x,Y)=>sub(sc(sq(sub(mul(sq(x),x),x)),64),
                      sc(sq(sub(make(1),sc(sq(x),9))),Y));
 return {G,zero};
}
let trials=0;
for(let f=1;f<=3;f++){
 const digits=Array.from({length:3**f},(_,n)=>Array.from({length:f},(_,i)=>Math.floor(n/3**i)%3));
 for(let Y=1;Y<81;Y++)if(Y%3!==0){
  const a=ring(f,3);
  let roots=digits.filter(x=>a.zero(a.G(x,Y)));
  const k=Y%3===1?3:2, count=(f%k===0?6:0);
  assert(roots.length===count);
  for(let b=1;b<4;b++){
   const z=ring(f,3**(b+1));
   roots=roots.map(r=>{
    const lifts=digits.map(v=>r.map((u,i)=>u+3**b*v[i]))
                     .filter(x=>z.zero(z.G(x,Y)));
    assert(lifts.length===1);trials+=digits.length;return lifts[0];
   });
  }
 }
}
return trials;
```
