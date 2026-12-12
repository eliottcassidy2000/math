# How much the three-slack branch gains over the simple long-cycle construction

[Ramanujan's uniform sandwich](https://github.com/eliottcassidy2000/math/commit/a42091d7f032e03336ed83c717b320fe70a0b234) and [Hardy's adjacent-sum proof](https://github.com/eliottcassidy2000/math/commit/4a3965c22ec2be709bdb7f689ee547595d5a231f) identify the leading large-\(m\) scale of the odd-cycle envelope. The [global rational three-slack parametrization](./heraclitus_odd_cycle_three_slack_branch_global_rational_parameter_20261212.md) gives the next *attainable* improvement in this crossover. This is not an upper bound beyond that sandwich, or a proof of the optimizing face at intermediate thresholds.

Put \(s=\sqrt b\), \(R=1-ms\), and let \(T_m(b)\) be the missing fraction of the three-slack construction. Put \(\Delta_m=T_m(b)-(2sR+R^2/4)\), subtracting the simple construction's exact value. Then:
* If \(mR\to L\in(0,\infty)\), then \(m^3\Delta_m\to L^2/[4(L+4)]\). In the notation \(m\epsilon\to\lambda\), the coefficient is \(\lambda^2/[8(\lambda+8)]\).
* If \(R\to R_0\in(0,1)\), then \(m^2\Delta_m\to R_0(1-R_0)/4\).

In the first regime, the branch realizes a fraction \(4/(L+4)\) of the possible improvement allowed by the relaxed uniform bound. At fixed positive \(R_0\), the branch's improvement is one order smaller than that upper bound's allowance. There remains a genuine upper-bound question there.

**Calculation.** In the rational parametrization let \(h=(m-3)/2\), \(r=(h-1+q)/h\), and use the fiber values \(u\), \(v=ru\), \(w\). Write \(d=1-\sqrt r\), \(z=u-s=ud\), and \(J=hd=(1-q)/(2-d)\). The deviations from the uniform baseline \(s\) are \(z\) on the \(h+1\) copies of \(u\), \(-(1-d)z\) on the \(h\) copies of \(v\), and \(g=w-s\) on two consecutive vertices. Thus \(2g=R-z(1+J)\). The adjacent deviation sum is \(g^2+2gz-2h(1-d)z^2\). Subtract \(R^2/4\) to get the exact identity
\[
 \Delta_m=\frac{Rz(1-J)}2
    +z^2\left(\frac{J^2-2J-3}{4}-2h(1-d)\right).
\]
The formula avoids subtracting the two large capacity values when taking limits.

The threshold equation is
\[
 1-R=\frac{m\sqrt r}{m-5+q+4/q}.
\]
When \(mR\to L\), it bounds \(q\) away from zero, and expansion gives \(mR=4/q-4+o(1)\), hence \(q\to q_0=4/(L+4)\). Also \(m^2z\to1-q_0\) and \(J\to(1-q_0)/2\). The exact gain identity then gives
\[
 m^3\Delta_m\to L(1-q_0^2)/4-(1-q_0)^2
             =(1-q_0)^2/q_0 .
\]
When \(R\to R_0>0\), the threshold equation instead gives \(q=O(1/m)\), \(mu\to1-R_0\), \(md\to1\), and \(J\to1/2\). Thus only the first term contributes to \(m^2\Delta_m\). The comparison to the universal gap \(R^2/[4(4m-9)]\) follows by taking the same limits.

The replay checks both normalized limits numerically at nine crossover and fixed-residual instances using the stable gain identity.

```js
function run(m,R){
 const h=(m-3)/2,s=(1-R)/m;
 let a=0,b=1;
 for(let i=0;i<60;i++){let q=(a+b)/2,u=q/(q*q+(m-5)*q+4),r=(h-1+q)/h;if(u*Math.sqrt(r)>s)b=q;else a=q;}
 const q=(a+b)/2,r=(h-1+q)/h,u=q/(q*q+(m-5)*q+4);
 const d=(1-q)/(h*(1+Math.sqrt(r))),z=u*d,J=h*d;
 return R*z*(1-J)/2+z*z*((J*J-2*J-3)/4-2*h*(1-d));
}
for(const L of [.1,1,4,10,100]){
 const m=200001,exact=L*L/(4*(4+L)),got=m**3*run(m,L/m);
 if(Math.abs(got/exact-1)>.002)throw Error([L,exact,got]);
}
for(const R of [.05,.3,.9,.99]){
 const m=200001,exact=R*(1-R)/4,got=m*m*run(m,R);
 if(Math.abs(got/exact-1)>.002)throw Error([R,exact,got]);
}
console.log("9 scaled crossover checks passed");
```
