# Relative Artin–Schreier traces beyond the first digit

The [first-digit relative trace](https://github.com/eliottcassidy2000/math/blob/6b8993df512bb7511067b5713306504452f2c4c9/research/project11-degree60-relative-residual-trace-exact-address.md) for the [degree-60 fourth-face residual](https://github.com/eliottcassidy2000/math/blob/42801a59d78f2c0887bf2db32ad2012841cf5980/research/project11-degree60-fourth-face-residual-norm-one-quadratic.md) reads 2(d−c) over F_5. Here is its precise higher-digit behavior in a **supplied polynomial lift of that residual shape**. No assertion is made that the actual fourth-face residual keeps that shape at higher digits.

Let p be odd, Y the chosen root of Y^p−Y−1 in the unramified degree-p extension R of Z_p, and c,d in Z_p. For a monic polynomial P of degree m<p with simple roots in Z_p having distinct residues, set R_(c,d)=P(Y+c)/P(Y+d). All denominators are units by the residue Artin–Schreier equation. Write Tr for the base trace.

## One trace with a fixed denominator address

For any base z, the logarithmic derivative of the defining polynomial gives
```
f(z)=Tr(1/(Y+z))=(1−p z^(p−1))/(−z^p+z−1).
```
Modulo p, this is the rational function f_0(z)=1/(z−z^p−1), taking value −1 and derivative −1 at each residue z∈F_p. Put s=c−d. In the partial fractions for R_(c,d)−1 in Y+d, the residues at the m roots have sum m s (the coefficient of the inverse first power at infinity). At residue level their reciprocal traces are all f_0(d), since their pole offsets are in F_p. Thus, as a rational function modulo p,
```
T_0 := Tr(R_(c,d)−1) ≡ m s f_0(d).
```
In the integral expression T_0 is divisible by s analytically, and the quotient is a unit, including at s=0 by continuity. Hence v_p(T_0)=v_p(c−d); equality to zero at a precision tests equality of the marks there. With d fixed, c↦T_0 reduces to an affine bijection and has unit c-derivative everywhere. Hensel gives a bijection modulo p^n for each n. **Fixing the numerator instead need not work**: at c−d≡1 the d-derivative is zero. For p=5 and P(z)=z²−1, the fixed numerator 1 gives T_0=8 mod 25 at both d=0 and d=5.

## Two or three weighted traces with neither address fixed

Now take P(z)=z²−1. Put T_j=Tr(Y^j(R_(c,d)−1)) for j=0,1,2. If T_0≠0 mod p^n, let k=v_p(T_0)<n and write s=p^k u. Divide T_0 by p^k to get A, and divide T_1,T_2 by T_0 unitwise to get W and R_2, all at precision p^(n−k). Partial fractions at the two roots ±1 give the following **rational** reductions, with p^k viewed as a fixed scalar parameter:
```
A ≡ 2u f_0(d),
W ≡ p^k u/2 − d,
R_2 − W² ≡ 1 − (p^k u)²/4.
```
For example the partial fraction coefficients are s+s²/2 and s−s²/2. Weighting by Y or Y² evaluates the pole coordinate 1−d or −1−d to the corresponding power in the residue trace. The polynomial division terms have traces Tr(1)=p and Tr(Y)=0 and hence vanish modulo p. All reductions are on the analytic expressions obtained after dividing out the common factor s, so they still hold when k>0.

The first digits of (A,W) determine u and d. The Jacobian determinant is 2 if k>0, and 2+u at k=0. Thus two reads suffice except for the unscaled residue s=−2. On that branch the derivative of the variance R_2−W² with respect to u is −u/2, a unit, and (W,R_2−W²) is a Hensel decoder once the first digits are known. Therefore three reads always recover **the signed difference modulo p^n** and, when k<n, the denominator address modulo p^(n−k). The missing common precision is necessary: translating both addresses by a multiple of p^(n−k) changes the quotient by a multiple of p^n, using R_(c,d)−1=s times an integral analytic function of (s,d).

The exceptional two-read failure is real: mod 25 the pairs (3,0) and (23,15) give the same (T_0,T_1)=(24,16), but their signed differences are 3 and 8, and T_2 is respectively 19 and 14. Merely taking both **unweighted reciprocal traces** also fails: (0,16) and (2,3) give the same ordered reciprocal (T_0,T_0 reversed)=(22,3) mod 25, though their differences are 9 and 24. These are witness pairs for these specific reads, not a lower bound against all possible two scalar functions.

Consequently at precision p^n the three moments have exactly 1+p(p^(2n)−1)/(p+1) distinct reports: one diagonal report, and for j=n−k from 1 to n, (p−1)p^(j−1) differences times p^j remaining denominator addresses. At p=5,n=3 this is 13,021. Compare the [two-parameter chord-ratio reconstruction](https://github.com/eliottcassidy2000/math/blob/da4e1832897dfde57e7d1452d80f79ecca5cd18e/research/project11-degree60-affine-donor-quotient-two-exact-ratio-reads.md): that reads the supplied donor chart, while this only reads polynomial residual addresses. Neither turns independent local repairs into one shared integral comparison.

```js
function run(p,n){
 const q=p**n,m=x=>((x%q)+q)%q;
 const pw=(x,k)=>{let y=1;for(let i=0;i<k;i++)y=m(y*x);return y;};
 const inv=x=>{for(let i=1;i<q;i++)if(m(i*x)===1)return i;throw Error([p,n,x]);};
 const two=inv(2), f=Array.from({length:q},(_,a)=>m((1-p*pw(a,p-1))*inv(m(-pw(a,p)+a-1))));
 function get(c,d){
  const s=m(c-d), A=m(s+s*s*two),B=m(s-s*s*two),a=d-1,b=d+1,z=f[m(a)],w=f[m(b)];
  return [m(A*z+B*w),m(A*(p-a*z)+B*(p-b*w)),m(A*(a*a*z-a*p)+B*(b*b*w-b*p))];
 }
 const map=new Map();let collisions=0;
 for(let d=0;d<q;d++){const single=new Set();
  for(let c=0;c<q;c++){
   const s=m(c-d),R=get(c,d);let Q=q;for(let u=s;u&&u%p===0;u/=p)Q/=p;
   if((R[0]===0)!==(s===0))throw Error("eq");
   single.add(R[0]);let sig=R.join(","), payload=s?[s,d%Q].join(","):"0";
   if(map.has(sig)){if(map.get(sig)!==payload)throw Error([p,n,c,d,R,s,map.get(sig),payload]);collisions++;}
   else map.set(sig,payload);
  }if(single.size!==q)throw Error("anchored");
 }
 if(p===5&&n===2){
  let a=get(3,0),b=get(23,15);
  if(a[0]!==b[0]||a[1]!==b[1]||a[2]===b[2])throw Error([a,b]);
  console.log({singular:[a,b],reciprocalPairs:[[get(0,16)[0],get(16,0)[0]],[get(2,3)[0],get(3,2)[0]]],frozenNumerator:[get(1,0)[0],get(1,5)[0]]});
 }
 return {p,n,checks:q*q,classes:map.size,collisions};
}
console.log([run(3,3),run(5,2),run(5,3),run(7,2)]);
```
