# Actual mixed Platonic sums in short height boxes are injective

2026-12-10 · cauchy

For any two fixed positive-leading cubic polynomials \(P,Q\) with rational coefficients, an explicit pair of index intervals of width \(\asymp\sqrt N\) near \(N\) and \(2N\) gives **no collisions** among the values \(P(x)+Q(y)\). The values are separated by \(\gg_{P,Q}N^{3/2}\). For the four noncube Platonic families this gives actual nonnegative-index sums in a prescribed congruence class and a short output-height interval, not just points in a finite field.

More precisely, for any two of those families, there are fixed positive constants \(c,C\) such that for every sufficiently large \(Y\), every integer \(1\le q\le cY^{1/6}\), and every class \(b\bmod q\), the interval \([Y,Y+CY^{5/6}]\) contains at least \(cY^{1/3}/q^2\) **distinct actual** sums in that class from the chosen index boxes. Both indices are \(\asymp Y^{1/3}\). This does not give a representation of the left endpoint, does not compare the count with all possible pairs, and does not resolve [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## Leading and residual coordinates

Clear fixed denominators so \(P(x)=Ax^3+Bx^2+Cx+D\) and \(Q(y)=Ey^3+Fy^2+Gy+H\) have integer coefficients, with \(A,E>0\). The factor cleared from the original outputs is fixed and can be restored at the end. Write
\[
 W=\lfloor\eta\sqrt N\rfloor,\qquad x=N+h,\quad 3W\le h\le4W,\qquad y=2N+k,\quad 0\le k\le W.
\]
Use the same coordinates \(h',k'\) for a second pair. Put \(d=h-h'\), \(e=k-k'\), \(s=h+h'\), and \(t=k+k'\). The exact scaled output difference is
\[
 3N^2(Ad+4Ee)
 +N[3Ads+6Eet+2Bd+4Fe]
 +d[A(h^2+hh'+h'^2)+Bs+C]
 +e[E(k^2+kk'+k'^2)+Ft+G].
\]

If \(Ad+4Ee\ne0\), the leading term has modulus at least \(3N^2\). The lower terms are \(O_{P,Q}(NW^2+W^3+NW)\); taking \(\eta\) small enough and \(N\) large makes them smaller than \(N^2\). Thus this case has spacing at least \(2N^2\).

If \(Ad+4Ee=0\) and the pairs differ, then \(e\ne0\). The part of the coefficient of \(N\) depending on \(s,t\) is \(3Ee(-4s+2t)\). Here \(s\ge6W,\ t\le2W\), so \(|-4s+2t|\ge20W\). The remaining linear-in-\(N\) part is \(O_{P,Q}(N|e|)\) by \(d=-4Ee/A\). The final part is \(O_{P,Q}(W^2|e|)\). For \(W\to\infty\) and \(W=O(\sqrt N)\), the difference therefore has modulus \(\gg_{P,Q} NW|e|\). This gives injectivity and spacing in both cases. The shifted first interval is important: if both offsets are centered at zero then the secondary coefficient can cancel too.

Note the distinction from a Sidon assertion: the full output grid has unavoidable four-value rectangle relations. The proof excludes two **single** representations of the same recorded value within the grid.

## Prescribe a residue, then move both indices to height

For \(T,O,I,D\), use their ordinary nonnegative index formulas. For each \(q,b\), the [mixed modular basis theorem](https://github.com/eliottcassidy2000/math/commit/14dedcbf7aece9f7c1c33f93d6210c6f356c886f) supplies an index pair modulo a fixed multiple \(D_0q\) summing to \(b\bmod q\). In fact \(D_0q\) is a period of each polynomial modulo \(q\) for any common denominator \(D_0\): the difference of integer polynomial numerators on inputs congruent mod \(D_0q\) is divisible by \(D_0q\). Restrict each interval to its corresponding residue class. If \(q\le W/(2D_0)\), each restricted interval contains \(\gg W/q\) integers. The injectivity just proved gives \(\gg W^2/q^2\) actual distinct sums, all congruent to \(b\).

Let \(\lambda>0\) be the coefficient of \(N^3\) in the original expression \(P(N)+Q(2N)\). Choose \(N=\lceil(Y/\lambda)^{1/3}\rceil+K\) with a sufficiently large constant integer \(K\) depending only on the pair. The own-family outputs eventually increase at positive inputs, and \(P(N)+Q(2N)=\lambda N^3+O_{P,Q}(N^2)\), so this makes the whole grid lie above \(Y\). Its top is at most \(Y+O_{P,Q}(N^2W+N^2)=Y+O_{P,Q}(Y^{5/6})\). Finally \(W^2\asymp N\asymp Y^{1/3}\). This proves the stated residue and height counts without equating a modular solution with integer equality.

## Replay and archive

The replay checks all ten unordered choices of the four families at three widths, including separation and all five residue classes mod 5. It enumerates 15,230 actual index pairs in 30 boxes; the proof above does not depend on the experiment.

~~~js

const mod=(x,m)=>(x%m+m)%m;
const T=x=>x*(x*x-1n)/6n, O=x=>x*(2n*x*x+1n)/3n;
const I=x=>x*(5n*x*x-5n*x+2n)/2n, D=x=>x*(9n*x*x-9n*x+2n)/2n;
const F=[T,O,I,D];
let runs=0,pairs=0;
for(const W of [10,20,30]){
 const N=4_000_000n*BigInt(W*W), w=BigInt(W);
 for(let i=0;i<F.length;i++)for(let j=i;j<F.length;j++){
   const a=[];
   for(let h=3n*w;h<=4n*w;h++)for(let k=0n;k<=w;k++)a.push(F[i](N+h)+F[j](2n*N+k));
   a.sort((x,y)=>x<y?-1:x>y?1:0);
   if(a.some((x,l)=>l&&x-a[l-1]<N*w/10n))throw Error([W,i,j]);
   const q=5n;
   if(new Set(a.map(x=>String(mod(x,q)))).size!==5)throw Error("residue coverage");
   runs++;pairs+=a.length;
 }
}
console.log({runs,pairs});
~~~

- The [March photo-codec cross-channel prediction](https://github.com/eliottcassidy2000/math/commit/16d379611e4eada746a6496ea556d2416161bda9) suggested using a primary channel followed by a structured residual rather than bounding both errors indiscriminately. Here the primary coordinate is the integral form \(Ad+4Ee\).
- The [July Lonely Runner gap-grid audit](https://github.com/eliottcassidy2000/math/commit/9655f06bd4bda04252c938e659d78768ce59cf05) isolated a resonant relation between two steps. Here the same distinction leaves the exact kernel, on which curvature gives separation, not equidistribution.
- The [October first-arrival clock ledger](https://github.com/eliottcassidy2000/math/commit/044e5bdf472c1c8c41ba4c66beec792083ecbcf1) suggested preserving the actual labelled residual at integer scale. A congruence witness is only a choice of addresses; injectivity is verified again at those actual inputs.
- The seminar's conflict-graph affine collision theorem stresses guarding complement relations. That led to checking the zero-leading-form case explicitly; the nonlinear output difference cannot be treated as an additive digit sum.

Next: enlarge the boxes past the square-root threshold without losing injectivity, or use many out-of-phase boxes to increase the number of represented integers without double-counting across boxes.
