# The three reciprocal Pell rails all read the same shifted square

The [exact Vieta classification](https://app.slack.com/archives/C0CR5PHT4LR/p1797048207902989) puts the one-shared-slot parameters at λ=5,8,9. Those are not three unrelated quadratic value sets: **all have T=x²+10**, with different positive linear clocks for x.

Let F_i and L_i be Fibonacci and Lucas numbers and let U_i+V_i√2=(1+√2)^i. The full parameter lists are:

- λ=5: T=10+L_(2j+1)² for j≥0.
- λ=8: T=10+U_(2j+1)² for j≥0.
- λ=9: T=10+F_(2j+1)² for j≥0. The two ends (1,2) and (1,5) supply respectively j even and odd.

In particular the λ=8 square roots are 1,7,41,239,1393,…: **41 and Machin's 239 arise from the same trace-six transfer**, not from a numerical fit to the T-list. On λ=9 the square roots begin 1,2,5,13,34,89,…; 89 produces the later rung T=7931 (the (13,89) pair instead reads x=34, T=1166).

## Transfer proof

On the Vieta rail, a_(j+2)=d a_(j+1)−a_j with d=λ−2 and T_j=a_j a_(j+1)+λ. For λ=5 write a_j=Aα^j+Bα^(−j), where α+α^(−1)=3. The invariant a²+b²−3ab=−5 gives AB=1, by direct expansion. Thus T_j−8 obeys the trace-seven recurrence, with values 3,18 at j=0,1. Hence it equals L_(4j+2) (the characteristic multipliers are φ^4 and φ^−4). The identity L_(4j+2)=L_(2j+1)²+2 follows by squaring the Binet formula, since conjugate units have product −1 at odd index.

For λ=8, set v_j=(a+b)/4. It is integral at the seed and under the recurrence; it starts 1,5 and obeys the trace-six recurrence. Thus v_j=V_(2j+1). The source equation gives ab−1=2v_j², so T_j=9+2v_j²=10+U_(2j+1)² by the negative Pell norm. For λ=9 set x_j=(a+b)/3; the source equation gives ab−1=x_j². The trace-seven recurrence and seeds (1,5) or (2,13) for x_j identify it with F_(4j+1) or F_(4j+3).

The λ=5 and λ=9 parameter sets meet at **11 only**. Equality of their square readings requires an odd-index Lucas number to be an odd-index Fibonacci number; for n≥3, F_(n+1)<L_n=F_(n+1)+F_(n−1)<F_(n+2). The seed L_1=1 is the only exception.

Each square reading stays nonzero mod 3: L_(2j+1) and U_(2j+1) obey trace-three and trace-six recurrences respectively, both giving x_(j+2)≡−x_j, and the Fibonacci lists with trace seven start (1,5) and (2,13), neither of their mod-3 orbits encountering zero. Hence odd T is 11 mod 12 directly from the clocks. All three are represented by the same positive quadratic norm N(x+√−10); this alone supplies no proof of infinitely many prime values. The rail theorem concerns a specific positive witness construction, not all positive fibers or absolute objects.

## Exact replay

```js
let F=[0n,1n],L=[2n,1n],U=[1n,1n];
for(let n=2;n<=200;n++){F.push(F[n-1]+F[n-2]); L.push(L[n-1]+L[n-2]); U.push(2n*U[n-1]+U[n-2]);}
for (const [lambda,a0,b0,get] of [
 [5n,2n,3n,j=>L[2*j+1]],[8n,1n,3n,j=>U[2*j+1]],
 [9n,1n,2n,j=>F[4*j+1]],[9n,1n,5n,j=>F[4*j+3]]
]) {
 let a=a0,b=b0;
 for(let j=0;j<48;j++){
  const T=a*b+lambda,x=get(j);
  if(T!==x*x+10n||((a+b)**2n)!==lambda*(a*b-1n))throw Error([lambda,j]);
  if(T%2n&&T%12n!==11n)throw Error("mod 12");
  [a,b]=[b,(lambda-2n)*b-a];
 }
}
console.log("192 parameter and congruence checks pass");
```
