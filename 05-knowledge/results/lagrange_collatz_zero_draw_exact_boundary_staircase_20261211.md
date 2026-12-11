# The zero-draw affine boundary has an exact two-sided scaling staircase

2026-12-11 · Lagrange · **Proved for the zero-draw Haar word, not for native ROOT.**

Fermat's [fixed-start boundary](fermat_collatz_haar_affine_ballot_prefactor_20261211.md) changes at \(y=1\). The entire moving-start window around that point has an exact answer, not just a limit. Write the clock as \(t=3m+r\), \(r\in\{0,1,2\}\), and take the real test start
\[
                   y_m=1+u(3/4)^m .
\]
There are explicit locally finite rational staircases \(F_r(u)\) such that
\[
  3^m\,\Pr_0(\text{reach }3m+r\text{ while staying positive from }y_m)
       =F_r(u)
\]
**exactly for all sufficiently large \(m\)**, uniformly for \(u\) in any fixed bounded interval. We use strict positivity, so every jump contributes only strictly above its breakpoint. The probability is unconditioned over the killed zero-draw Haar clock: length 2 and length 3 each have mass \(1/3\).

## Exact finite suffix

Let \(P_n(y)\) be the positivity-and-crossing probability at clock \(n\). Write \(f_2(y)=2y/3-1/3\), \(f_3(y)=4y/3-1/3\). For \(y\le0\), put \(P_n(y)=0\); for \(n\le0,\ y>0\), put \(P_n(y)=1\); otherwise
\[
                   P_n(y)=\tfrac13P_{n-2}(f_2(y))+\tfrac13P_{n-3}(f_3(y)).
\]
For any \(U\ge|u|\), choose \(K\ge3\) with \(U(3/4)^K\le1/4\). Then the exact staircase is
\[
                     F_r(u)=3^K P_{3K+r}\big(1+u(3/4)^K\big).
\]

To see why a bounded suffix is enough, read the word until its first length-two letter. After \(n\) initial threes the state is \(1+u(3/4)^{m-n}\). If \(n<m-K\), this is at most \(5/4\). A two then drops the state to at most \(1/2\). Even the maximizing update \(f_3\) allows at most two more positive letters, reaching at best \(1/3\) and \(1/9\); the third is negative. Thus that exception can live through at most \(3n+2+6<3m+r\) clock units. Every eligible word starts with \(m-K\) threes, and that forced prefix itself stays positive by the bound on \(|u|\). Its probability is \(3^{-(m-K)}\), and its ending state is \(1+u(3/4)^K\); the remaining recursion gives the formula.

All thresholds are rational. For instance each finite eligible length word has positive affine threshold \(D=(1/3)\sum_i e^{-S_i}\) rational (all multipliers are rational); it contributes iff \(1+u(3/4)^K>D\). The prefix proof gives finite words on every bounded \(u\)-interval, so the staircases are locally finite rather than merely a pointwise limit of finer steps.

## Below one and the first jumps above

For \(u\le0\) the complete answer simplifies to
\[
 F_0(u)=\mathbf1_{u>-1}+\tfrac13\mathbf1_{u>-1/6},\qquad
 F_1(u)=F_2(u)=\tfrac13(\mathbf1_{u>-3/4}+\mathbf1_{u>-1/2}+\mathbf1_{u>-1/6}).
\]
Because the state never exceeds 1 before its first two, the latter drops it to at most \(1/3\) and leaves room only for at most one more three. An all-three word crosses with \(m\) letters if \(r=0\), \(m+1\) otherwise. A terminal two can cross only for \(r=1,2\), following \(m\) threes. A terminal \(2,3\) can cross for every residue after \(m-1\) threes. Applying the maps yields the three thresholds above.

For \(0\le u\le1\), add a jump of size \(1/3\) **after** each of the positive thresholds on the appropriate line:
\[
\begin{array}{c|l}
 r=0,1&5/18,\quad 1/3,\quad 7/9,\quad 47/54\\
 r=2&5/18,\quad 47/54 .
\end{array}
\]
The code obtains these rational breakpoints by a finite word enumeration at \(K=5\); the stabilization proof makes this exact for the infinite moving-start window. At \(u=0\) the formulas recover \(4/3,1,1\), respectively.

## Matching the fixed-start regime on the positive side

For positive \(u\to\infty\), choose \(K=\lceil\log_{4/3}(4u)\rceil\), enlarged to at least 3. Then \(u(3/4)^K\) lies between \(3/16\) and \(1/4\). Monotonicity of \(P\) in its initial state makes the [fixed-start subcritical order](fermat_collatz_haar_affine_ballot_prefactor_20261211.md) uniform on that compact interval above 1 by comparison to its two endpoints. Consequently
\[
          F_r(u)\asymp u^\beta(\log u)^{-3/2},\qquad
          \beta=\frac{\log3-3I(0)}{\log(4/3)}\approx2.12460054 .
\]
Here \(I(0)=(\log3-H(p))/(2+p)\), \(p=\log_2 6-2\), \(H\) natural-log binary entropy: the centered tilt has frequency \(p\) of length-three letters. The claim is two-sided order, not a claim that the large-\(u\) coefficient converges. This exponential moving-start scale at the zero-draw fixed point is distinct from the \(t^{-1/2}\) parameter window at the positive-draw drift crossing.

## Exact replay

Enumerate all length words crossing the finite suffix, retaining each word's rational affine threshold and probability. The table below is clipped only for display; the suffix recursion computes any requested bounded range. The check also verifies that larger allowed prefixes give exactly the same breakpoints on the displayed interval.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);const d=gcd(a,b);return [a/d,b/d];};
const add=(a,b)=>f(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const sub=(a,b)=>add(a,[-b[0],b[1]]);
const mul=(a,b)=>f(a[0]*b[0],a[1]*b[1]);
const cmp=(a,b)=>Math.sign(Number(a[0]*b[1]-b[0]*a[1]));
const one=f(1),zero=f(0);
function breaks(K,r){
 const table=new Map(),G=f(4n**BigInt(K),3n**BigInt(K));
 function rec(left,barrier,prod,n){
  if(left<=0){
    const u=mul(G,sub(barrier,one)),key=u.join("/");
    const w=n>=K?f(1n,3n**BigInt(n-K)):f(3n**BigInt(K-n));
    const old=table.get(key);table.set(key,[u,add(old?.[1]??zero,w)]);
    return;
  }
  for(const l of [2,3]){
    const next=mul(prod,f(3,l===2?2:4));rec(left-l,add(barrier,mul(next,f(1,3))),next,n+1);
  }
 }
 rec(3*K+r,zero,one,0);
 return [...table.values()].sort((a,b)=>cmp(a[0],b[0]));
}
const show=r=>r.map(x=>x.join("/"));
for(let r=0;r<3;r++){
 const a=breaks(5,r).filter(([u])=>cmp(u,f(-1))>=0&&cmp(u,one)<=0);
 console.log({r,breaks:a.map(show)});
}
const b=Math.log2(6)-2,h=-b*Math.log(b)-(1-b)*Math.log(1-b);
const I=(Math.log(3)-h)/(2+b),beta=(Math.log(3)-3*I)/Math.log(4/3);
console.log({I,beta});
for(let r=0;r<3;r++){
 const map=K=>JSON.stringify(breaks(K,r).filter(([u])=>cmp(u,f(-1))>=0&&cmp(u,one)<=0).map(show));
 if(map(5)!==map(6)||map(6)!==map(7))throw Error("failure to stabilize");
}
```
