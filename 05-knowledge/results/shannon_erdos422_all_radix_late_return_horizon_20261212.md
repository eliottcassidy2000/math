# A late-return horizon for every integer radix in Hofstadter Q

Extend [Gauss's exact ternary horizon](https://github.com/eliottcassidy2000/math/commit/161873286fa6fddc1070878b321a3102cbcb2b34) for [Erdős #422](https://google-deepmind.github.io/formal-conjectures/src/FormalConjectures/ErdosProblems/%C2%AB422%C2%BB/). The bound \(3Q(j)\le2j+1\) is not required for this type of argument: **any fixed upper slope strictly below one**, with a known intercept, yields an explicit conditional return cutoff. A power-sized margin from the diagonal, even when the slope tends to one, still yields a finite cutoff. These are conditional results; neither margin is claimed for the infinite ordinary Q sequence.

## 1. The signed radix family and an exact intercept repair

For an integer \(d\ge3\), define
\[
L_d(1)=L_d(2)=1,\qquad
L_d(n)=L_d\!\left(\left\lceil\frac{n+d-2}{d}\right\rceil\right)
       +L_d\!\left(\left\lceil\frac{n+2d-3}{d}\right\rceil\right) \quad(n\ge3).
\]
Both parents are earlier, and monotonicity follows by induction because both parent functions are nondecreasing, including the initial step \(L_d(3)=2\). If \(dQ(j)\le(d-1)j+1\) at all earlier indices of a defined prefix, the lower bounds on its two parent addresses are exactly the two ceilings above; induction gives \(Q(n)\ge L_d(n)\).

The increment \(D(n)=L_d(n+1)-L_d(n)\) starts at \(D(1)=0,D(2)=1\). For \(n\ge3\) it can rise only at one of the disjoint residues \(n\equiv2,3\pmod d\). Under \(v=n-1\) the corresponding backward rules remove the radix-\(d\) digit \(1\) or \(2-d\), respectively. In fact at \(n=dk+2\) the first ceiling rises and the increment is \(D(k+1)\), and at \(n=dk+3\) the second rises and the increment is \(D(k+2)\). Thus \(D(n)=1\) exactly when \(n-1\) is the value of a nonempty radix-\(d\) word with leading digit 1 and all other digits in \(\{2-d,1\}\). In this convention all those words are positive. For length \(\ell\) the smallest value is \((d^{\ell-1}+d-2)/(d-1)\), one more than the previous length's largest value; within one length a differing digit outweighs the entire remaining tail. Hence the \(m\)-th rise occurs at \(n=J_d(m)+1\), where \(J_d\) replaces the binary digits \(0,1\) of \(m\) by \(2-d,1\) in radix \(d\). In particular
\[
J_d(1)=1,\quad J_d(2m)=dJ_d(m)+2-d,\quad J_d(2m+1)=dJ_d(m)+1.
\]
The last possible index for a value at most \(m\) under this envelope is \(J_d(m)+1=\Theta_d(m^{\log_2 d})\).

Now allow an integer intercept \(c\) in \(dQ(j)\le(d-1)j+c\). Put
\[
K=\max\!\left(0,\left\lceil\frac{c-1}{d-1}\right\rceil\right),\qquad C=L_d(K+2).
\]
For each actual parent \(a=n-Q(n-1)\), \(b=n-Q(n-2)\), the shifted addresses \(a+K,b+K\) dominate the two reference ceilings at \(n+K\), because \(c\le1+(d-1)K\). The seed inequalities \(C Q(i)\ge L_d(i+K)\) for \(i=1,2\) hold by definition. Induction using both shifted parents gives
\[
C Q(n)\ge L_d(n+K).
\]
Consequently a visit to value \(m\) at \(n\) requires
\[
n\le J_d(Cm)+1-K,
\]
or else the stipulated cap has failed first. If a globally defined Q has \(\limsup Q(n)/n<1\), some \(d\ge3\) and finite \(c\) satisfy the hypothesis, though without explicit constants this is not an effective numerical certificate. For \(c=1,d=3\) this is Gauss's bound. For example with \(c=1,d=4\), the last index for value 7 is at most \(22\), replacing the ternary signed digits by \(-2,1\).

## 2. Even a sublinear margin can block later visits

Suppose for known \(\kappa>0,\ 0<\alpha<1,\ J_0\ge1\) a total Q satisfies \(j-Q(j)\ge\kappa j^\alpha\) for \(j\ge J_0\). Put \(T=J_0+2,\ c_0=\min(1,\kappa 3^{-\alpha})\), and \(b=-\log c_0/(1-\alpha)\). Both parent addresses of any \(n\ge T\) are at least \(c_0 n^\alpha\). Along every path in the two-parent tree, as long as it stays above \(T\), the log of the index at depth \(u\) is at least \(\alpha^u\log n-b\). If \(\alpha^{h-1}\log n\ge b+\log T\), all paths have at least \(h\) legal generations. Expanding the recurrence to depth \(h\) gives at least \(2^h\) positive summands. With \(h=1+\lfloor\log_2m\rfloor\), a value at most \(m\) therefore cannot occur for
\[
\log n\ge (b+\log T)\,\alpha^{-\lfloor\log_2m\rfloor}.
\]
This gives a stretched-exponential return horizon even when \(Q(n)/n\) is permitted to approach one. It forces \(Q\to\infty\) but supplies neither a proof of the margin nor a global density theorem.

This distinction matters for [the five-collision certificate](shannon_erdos422_hofstadter_q_sharp_fifth_collision_hole_certificate_20261212.md): finiteness of the horizon for each value does not alone give the near-linear cutoff that preserves the observed linear number of early holes. One can instead run the occupancy certificate at the appropriate computed horizon; to conclude infinite omissions that statistic must still be positive at arbitrarily large scales.

## Replay

The following checks 2,799,972 envelope recurrences, 5,154 exact signed-radix inverses, 222,880 intercept comparisons, and the stated finite Q comparisons. The mathematical proof of the bounds does not depend on extrapolating the data.

~~~js

const max=200000, ceil=(a,d)=>Math.floor((a+d-1)/d);
function J(d,m){
 if(m===1)return 1;
 const h=J(d, m>>1);
 return m&1?d*h+1:d*h+2-d;
}
let rec=0, inverse=0, affine=0;
for(let d=3;d<=16;d++){
 const L=new Uint16Array(max+1),C=new Uint16Array(max+1);
 L[1]=L[2]=1;
 for(let n=3;n<=max;n++){
    L[n]=L[ceil(n+d-2,d)]+L[ceil(n+2*d-3,d)];
    if(L[n]<L[n-1])throw Error("monotonicity");
    rec++;
 }
 for(let m=1;J(d,m)+2<=max;m++){
    const j=J(d,m);
    if(L[j+1]!==m||L[j+2]!==m+1)throw Error("inverse");
    inverse++;
 }
 for(let c=1;c<=40;c++){
   const K=ceil(c-1,d-1), scale=L[K+2];
   C[1]=C[2]=1;
   for(let n=3;n<=400;n++){
     const a=Math.max(1,ceil(n+d-1-c,d)),b=Math.max(2,ceil(n+2*d-2-c,d));
     C[n]=C[a]+C[b];
     if(scale*C[n]<L[n+K])throw Error("shift");
     affine++;
   }
 }
}
const N=1<<18,Q=new Uint32Array(N+1),last=new Uint32Array(N+1);
Q[1]=Q[2]=1;last[1]=2;
for(let i=3;i<=N;i++){const a=i-Q[i-1],b=i-Q[i-2];if(a<1||b<1)throw Error("Q");last[Q[i]=Q[a]+Q[b]]=i;}
for(const d of [3,4,5,10,16]){
 for(let j=1;j<=N;j++)if(d*Q[j]>(d-1)*j+1)throw Error("chosen cap not observed");
 for(let m=1;J(d,m)+1<=N;m++)if(last[m]>J(d,m)+1)throw Error("Q beyond certified window");
}
console.log({rec,inverse,affine});

~~~
