# Every Mersenne delay has an optimal invisible Gilbreath switch

**Unconditional for admissible tuples.** For every fixed \(r=2^m-1\), \(m\ge2\), disjoint fully guarded one-point switches can first disappear at row \(r\) with sharp packing span
\[
 \Theta_r\!\bigl(k(\log k)^{(r+2)/(r+1)}\bigr).
\]
The exponents are \(5/4,9/8,17/16,33/32,\ldots\). This gives a matching construction for [the third-row two-equation mechanism](gilbreath_third_row_switch_sharp_five_fourths_20261212.md) at every Mersenne depth and answers [Euler's row-seven prediction](https://app.slack.com/archives/C0CR5PHT4LR/p1797063262351159). All branches are residue-admissible; no claim is made that they occur among consecutive primes.

## Build the perturbation first, then invert the signed rows

Take \(2r+2\) raw half-gaps, indexed 0 through \(2r+1\), and move the point between gaps \(r,r+1\) by an even \(\delta>0\). The unit perturbation \(u^{(0)}\) has entries \(1,-1\) there and zero elsewhere. Define \(u^{(h+1)}=|\Delta u^{(h)}|\) up to \(h+1=d=r-2\), where \(\Delta\) is forward difference. Its first active words are \((1,2,1)\) and \((1,1,1,1)\). Thereafter it stays binary, so the active word is Pascal row \(h+1\) mod 2, of length \(h+2\). At \(d=r-2\), for \(r\ge7\), Lucas makes the active word \(1,0,1,\ldots,0,1\), because \(r-1=2^m-2\). For \(r=3\), the active word is instead \((1,2,1)\). In either case its differences, including both transitions to zero, have absolute value one.

The depth-\(d\) perturbation is supported in slots \(2,\ldots,r+1\), so the two outermost comparisons at depth \(d+1=r-1\) are unchanged. Prescribe a positive depth-\(d\) baseline \(A^{(d)}\) as follows:
- On those two outside comparisons put signed difference \(+\delta/2\).
- On all the affected comparisons put a signed baseline difference strictly between 0 and \(-\delta\Delta u^{(d)}\). Choose at least one away from its midpoint; for an integer witness use \(-\delta\Delta u^{(d)}/4\) with \(\delta=4\).
- Translate the whole row sufficiently far up that both \(A^{(d)}\) and \(B^{(d)}=A^{(d)}+\delta u^{(d)}\) are positive.

Now reconstruct the raw gaps by signed integration. For each earlier depth \(h\), assign \(\epsilon_j^{(h)}=\operatorname{sgn}(\Delta u^{(h)}_j)\), using \(+1\) at zero. Integrate
\[
 \Delta A^{(h)}_j=\epsilon_j^{(h)}A^{(h+1)}_j
\]
from an arbitrary constant, then add enough to make both lifts at depth \(h\) positive. The same signs work in the other branch because
\[
 \Delta(A^{(h)}+\delta u^{(h)})_j=
 \epsilon_j^{(h)}(A^{(h+1)}_j+\delta u^{(h+1)}_j).
\]
Thus these are strict actual comparison chambers, not independently guessed signs.

At row \(r-1\), the affected comparisons have opposite signs before the absolute value and therefore the two outputs sum to \(\delta\) coordinatewise. The outside outputs agree at \(\delta/2\). The complete row is complemented about \(\delta/2\), and its two versions differ somewhere. Row \(r\) agrees. If any earlier row agreed, row \(r-1\) would also agree, so this is first erasure. The move conserves the sum and changes only two raw gaps by an even amount. The prescribed \(2r+2\) raw gaps contain all affected depth-\(r\) cones, so one can glue any exterior.

## Only two equations, and the dense set is the full set

Each outside comparison at depth \(r-1\) lies in a cone entirely unaffected by the perturbation. Every comparison sign in each such cone is \(+\), including its final comparison by construction. Thus each outside equation is simply \(\Delta^{r-1}\) on its \(r\)-gap rail, equated to \(\delta/2\). In the actual point sites it is the order-\(r\) signed binomial stencil using \(r+1\) distinct guards, and every stencil coefficient is nonzero. The left and right guards are disjoint. Each equation additionally uses the same two alternative mobile sites through \(\delta\).

These are the **only** required equations in our open chamber. The interior complement identities hold automatically from the sign choices and the unit perturbation. The \(2r+4\) site forms consequently have rank \(2r+2\) including translation. Any nonzero relation on a single outside stencil has support \(r+3\); a combination of both stencils retains at least \(2r+2\) guards. A proper subset has at most one dependency, since both relations together use the whole site set. Hence the largest subset density is the full-set value
\[
 \frac{2r+4}{2r+2}=1+\frac1{r+1};
\]
a dependent proper subset has density at most \((r+3)/(r+2)\). Scale the shape lattice at the finitely many small primes to make each site union locally admissible, preserving the chamber and density. Apply [the rank-density packing law](https://github.com/eliottcassidy2000/math/commit/69678e5b5b653a6c15bc7d807795902366b3bc3d).

## Optimality and the unrestricted exponent

The two outside affected depth-\(r\) equations in *any* guarded one-point switch, at any fixed \(r\), are independent: the moved raw endpoint has coefficient \(\pm1\) in either signed linear chamber formula, and a nonzero move forces one nonzero raw coefficient on each of the disjoint left and right rails. This is the general version of the lower bound used at row three. Every such chamber has dimension at most \(2r+2\), against \(2r+4\) sites; ties can be included by choosing either signed formula at a zero. The finite union of chambers and the lower half of the same packing law give \(\Omega_r(k(\log k)^{(r+2)/(r+1)})\) for admissible union. Our Mersenne chambers attain it.

If the allowed latency can be chosen freely, the least span \(N(k)\) satisfies
\[
 c\,k\log k \ \le\ N(k)\ \le\ C_\epsilon k(\log k)^{1+\epsilon}
 \qquad (\epsilon>0).
\]
For the lower bound keep one fixed guard per copy. A set of \(k\) distinct admissible translated points in an interval already needs span \(\Omega(k\log k)\), the one-site case of the same sieve theorem. For the upper bound choose a fixed sufficiently large Mersenne delay before letting \(k\) grow. Thus \(N(k)=k(\log k)^{1+o(1)}\) on the logarithmic exponent scale. No uniform estimate of the constants in \(r\), and no \(O(k\log k)\) upper bound, is claimed.

## Archive draws and exact witnesses

- [Sierpiński tournament scaling](https://github.com/eliottcassidy2000/math/commit/09bb9668ec1833f122a2ab02d68c8b686f20f6d1): once the defect profile is binary, Pascal support, not its unsigned magnitude, determines where the sign changes can fit.
- [Binomial inversion between simplices and cuboids](https://github.com/eliottcassidy2000/math/commit/881e849eec0a4a57e055cfb1c4ea2c9b5f526fcf): reverse the layer order. Here signed integration builds actual positive ancestor rows from the desired last affected layer.
- [Signed Pascal tower carry/borrow analysis](https://github.com/eliottcassidy2000/math/commit/26154e9e80c69892dd04fc007680c7b7b0e1e649): keep the perturbation separate from the baseline so that a binary support condition determines which *integer* comparisons can be made complementary.

BigInt replay constructs and checks first erasure at depths \(3,7,15,31,63,127\). These examples illustrate the sign construction, not uniform bounds for their sizes.

```js
const abs=x=>x<0n?-x:x;
const D=a=>a.slice(1).map((x,j)=>abs(x-a[j]));
const integrate=(d,start)=>[start,...d.map(x=>(start+=x))];
function build(r){
 const delta=4n,n=2*r+2,d=r-2,U=[Array(n).fill(0n)],E=[];
 U[0][r]=1n;U[0][r+1]=-1n;
 for(let h=0;h<d;h++){
  const u=U[h],du=u.slice(1).map((x,j)=>x-u[j]);
  E.push(du.map(x=>x<0n?-1n:1n));U.push(du.map(abs));
 }
 const u=U[d],w=u.slice(1).map((x,j)=>{
  const b=x-u[j], outer=j===0||j===u.length-2;
  if(outer ? b!==0n:abs(b)!==1n)throw Error([r,j,b]);
  return outer?2n:-b;
 });
 let a=integrate(w,0n);
 function lift(a,u){let lo=0n;for(let j=0;j<a.length;j++){if(a[j]<lo)lo=a[j];if(a[j]+delta*u[j]<lo)lo=a[j]+delta*u[j];}return a.map(v=>v+1n-lo);}
 a=lift(a,U[d]);
 for(let h=d-1;h>=0;h--)a=lift(integrate(a.map((v,j)=>v*E[h][j]),0n),U[h]);
 const b=a.map((v,j)=>v+delta*U[0][j]);
 let Y=a.slice(),Z=b.slice(),first=-1;
 for(let h=1;h<=r;h++){
  Y=D(Y);Z=D(Z);
  if(first<0&&Y.every((v,j)=>v===Z[j]))first=h;
 }
 if(first!==r||a.reduce((s,x)=>s+x,0n)!==b.reduce((s,x)=>s+x,0n))throw Error([r,first]);
 return {r,first,span:a.reduce((s,x)=>s+x,0n).toString(),digits:a.reduce((s,x)=>s+x,0n).toString().length,exponent:[r+2,r+1]};
}
for(let m=2;m<=7;m++)console.log(build(2**m-1));
```
