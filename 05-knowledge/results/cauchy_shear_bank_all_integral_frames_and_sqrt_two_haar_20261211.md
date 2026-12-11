# All integral frames at the first Haar scale, including the square-root-two wall

For a fixed finite integer set \(Q\supset\{0,1,2\}\), consider the distinct primitive-line test at shears \(qD+e_q\), budget \(T/\sqrt D\), fixed detunings \(e_0=e_1=0\). Write \(P_D(T)\) for its Haar probability. This extends [Kaczynski's two-frame law below \(\sqrt2\)](kaczynski_detuned_shear_bank_haar_spline_and_secondary_frame_20261211.md), building on his [exact marked-frame unfolding](kaczynski_gonality_bank_exact_partition_frame_law_20261211.md). It keeps nonunimodular first pairs and allows any fixed bounded \(T\), not just the interval below determinant two. It is not a finite-prime rate or an integer activation result.

## Formula

Use integer parameters \(d,b,c>0\), \(0\le r<d\), \(\gcd(r,d)=1\), and define
\[
 K=\sqrt{2dbc},\qquad
 g_q=\gcd(dcq,\,2b(q-1)-rcq).
\]
Keep the rows with \(g_2=2d\). For a given compact budget range the sum below is finite: one can enumerate \(d,b\le\lfloor T_{\max}^2\rfloor+1\), \(c\le\lfloor2T_{\max}^2\rfloor+1\). Put \(H_q=K/g_q\), \(x_1^*=\sqrt{2db/c}\), and let \(V_{d,b,c,r}(T)\) be ordinary volume in \((z_0,z_1,B)\) defined by
\[
 \left|-2b(q-1)z_0+cqz_1+cq(q-1)B+K e_q\right|
       \le Tg_q-K \quad(q\in Q).
\]
Uniformly for \(T\) in the compact range,
\[
 D^3P_D(T)=\sum_{d,b,c,r}\frac{V_{d,b,c,r}(T)}{2d x_1^*\zeta(2)}+O(D^{-1}).
\]
The affine coordinates in this polytope generate every quadratic read on \(Q\). Thus the exact first budget for a single row is the maximum of the individual \(K/g_q\) and, over quartets \(I\subset Q\), the numbers
\[
 \frac{K\bigl(\bigl|\sum_{i\in I}w_i e_i\bigr|+\sum_{i\in I}|w_i|\bigr)}
      {\sum_{i\in I}|w_i|\,g_i},\qquad
 w_i=\frac1{\prod_{j\in I\setminus\{i\}}(i-j)}.
\]
The quartet follows from the one-dimensional range of the divided difference on the box of permitted ordinates. Helly for the quadratic coefficient space \(\mathbb R^3\) makes these tests sufficient, generalizing the Euler–Hadamard certificate to each determinant frame. This is the infimum for positive volume: strict increase of budget above it makes every slab inequality strict at the previous witness.

## Classification and coarea

Use \(D^{-1/2}\) coordinate units, orient each line by positive first coordinate, and write it \((x_q,z_q-(qD+e_q)x_q)\). Each mark has at most one primitive line for large \(D\): two vectors in the same scaled diamond have determinant less than one in physical coordinates. For distinct marks and bounded readouts,
\[
 \det_{\rm phys}(v_i,v_j)=-(j-i)x_i x_j+O(D^{-1}).
\]
The nonzero integer determinants force positive \(x_i\) bounded away from zero and fix \(d=-\det(v_0,v_1)\), \(b=-\det(v_1,v_2)\), \(c=-\det(v_0,v_2)\). It follows that \(x_0=x_0^*+O(D^{-1})\), \(x_1=x_1^*+O(D^{-1})\), where \(x_0^*=\sqrt{dc/(2b)}\). In particular \(x_1=\kappa x_0+B/D\) with \(\kappa=2b/c\) and bounded \(B\).

In the determinantal orientation of this pair, take the unique complementary vector \(u\) with \(v_1=r v_0+d u\), \(\det(v_0,u)=-1\), \(0\le r<d\). Existence and uniqueness follow by extending the primitive \(v_0\) and reducing the first coordinate of \(v_1\) modulo \(d\); primitivity of \(v_1\) gives \(\gcd(r,d)=1\). Write a new ray as \(M v_0+N u\); its integer coordinates are bounded by the two pairwise determinant bounds on the fixed bank. The coefficient of the order-\(D\) ordinate vanishes precisely when
\[
 dcq\,M+[2b(q-1)-rcq]N=0.
\]
Indeed a nonzero, bounded discrete coefficient cannot give a bounded ordinate for large \(D\). Positive orientation and primitivity leave exactly the column
\[
 (M,N)=\frac{(rcq-2b(q-1),\,dcq)}{g_q}.
\]
It has determinant coordinates \(v_q=m_qv_0+n_qv_1\), \(m_q=-2b(q-1)/g_q,\ n_q=cq/g_q\). The condition \(g_2=2d\) makes the determinants of the initial triple equal to the specified \(d,b,c\), and all columns give distinct rays since \(\det_{\rm frame}(v_i,v_j)=K^2(j-i)/(g_i g_j)\). Their physical horizontal costs and normalized ordinates are \(H_q+O(D^{-1})\) and
\[
 \frac{-2b(q-1)z_0+cqz_1+cq(q-1)B+K e_q}{g_q}+O(D^{-1}),
\]
respectively.

Conversely, solve the determinant equation \(x_0x_1+(x_1z_0-x_0z_1)/D=d\) by its positive root after substituting \(x_1=\kappa x_0+B/D\). Its derivative is \(2x_1^*+O(D^{-1})\). The chosen columns then produce the unique marked rays. Coarea in \((v_0,u)\) on determinant minus one has density \(1/\zeta(2)\); after transformation to \((v_0,v_1)\) the full Jacobian is \(d^2\), and the determinant constraint rescales its delta density by \(d\), leaving \(1/d\). The four physical coordinates contribute \(D^{-2}\), the \(B\) coordinate \(D^{-1}\), and the determinant derivative the remaining \(1/(2x_1^*)\). There is no sign or frame multiplicity since each marked ray has a unique positive vector. The first three ordinates give a nonsingular coordinate system (the derivative of the third with respect to \(B\) is \(c/d\)); hence all feasible regions lie in a fixed box. Moving their finitely many affine slab endpoints by \(O(D^{-1})\) changes volume by \(O(D^{-1})\), including empty or degenerate slices. This proves uniformity at fixed budgets. It does not give relative errors at the much narrower compatible walls.

## Exactly three new frames open at \(\sqrt2\) on four consecutive marks

Take \(Q=\{0,1,2,3\}\), all detunings zero, and \(1\le T<\sqrt{5/2}\). The frame bounds give \(d,b\le2,c\le4\) for the limiting volume; the \(g_2\) test and horizontal inequality yield
\[
\begin{array}{c|c|c}
(d,b,c,r)&(g_0,g_1,g_2,g_3)&\max_q H_q\\ \hline
(1,1,2,0)&(2,2,2,2)&1\\
(1,1,1,0)&(2,1,2,1)&\sqrt2\\
(1,1,4,0)&(2,4,2,4)&\sqrt2\\
(2,2,4,1)&(4,4,4,4)&\sqrt2.
\end{array}
\]
This is a finite exact check over \(d,b,c,r\), reproduced below. The old 3:2 frame fails at mark 3 throughout this interval.

For \(\varepsilon=T-\sqrt2\ge0\) the *extra* limiting mass above the original arithmetic frame is exactly
\[
 \frac{1}{\zeta(2)}
 \left(\frac23\varepsilon^2+\frac{22\sqrt2}{27}\varepsilon^3\right).
\]
Each of the two asymmetric frames has two narrow slabs. Put \(h=T-1/\sqrt2\) and call the normalized ordinates \(R_q\). In the first asymmetric frame use \((R_0,R_1,R_3)\), whose absolute Jacobian from \((z_0,z_1,B)\) is \(6\). The \(R_2\) inequality is automatic on their box since \(R_2=(R_3+3R_1-2R_0)/6\) and \(\varepsilon\le h\). This gives \(V=4h\varepsilon^2/3\). In the second asymmetric frame use \((R_0,R_1,R_2)\) with Jacobian \(4\). At fixed \(R_0,R_2\), the \(R_3\) restriction gives a whole \(R_1\)-interval of length \(2h/3\) within its own slab, since \(R_3=3R_2/2-3R_1+R_0/2\). This gives \(V=2h\varepsilon^2/3\). Each contributes \(\sqrt2 h\varepsilon^2/(3\zeta(2))\) after coarea. The index-two frame has the same normalized geometry as the regular arithmetic frame but with \(h\) replaced by \(\varepsilon\) and coarea multiplied by \(1/(2\sqrt2)\); its contribution is \(8\varepsilon^3/(27\sqrt2\,\zeta(2))\). Thus three frames sharing a wall need not share its opening exponent. This is distinct from the compatible \(D^{-6}\) and tied \(D^{-9}\) walls and from the below-\(\sqrt2\) missing-address example.

## A linear opening just above the earlier cutoff

Fermat's exclusion of a linear opening *below* \(\sqrt2\) is sharp as a budget-range statement. On the regular sparse bank \(\{0,1,2,4\}\), the row \((1,1,1,0)\) has mask \((2,1,2,2)\), so only mark 1 has cost \(\sqrt2\). Set \(h=T-1/\sqrt2\) and \(\varepsilon=T-\sqrt2\). The divided-difference identity for these ordinates is \(R_4=6R_2-4R_1+3R_0\). Use coordinates \((R_0,R_1,R_4)\), whose Jacobian is 6. In the box with half-widths \(h,\varepsilon,h\), the recovered \(R_2\) has magnitude at most \((4h+4\varepsilon)/6\), so its own constraint is automatic when \(\varepsilon\le h/2\). In this range the frame's exact added Haar coefficient is
\[
 \frac{2h^2\varepsilon}{3\sqrt2\,\zeta(2)}
   =\frac{\varepsilon}{3\sqrt2\,\zeta(2)}+O(\varepsilon^2).
\]
This is the contribution of the new frame, not the total probability (the arithmetic frame already has positive mass). For the four consecutive marks, the extra mark 3 would have the same horizontal cost as mark 1, changing this very frame from linear to quadratic.

## Tournament dictionary and archive draws

Use one vertex per ordered address, orient the edge by the sign of its ordered physical determinant, and mark it with the positive determinant value. The unmarked tournament is transitive and forgets everything except the bank size. Even **all** edge marks can lose the integral orbit: take \(d=b=4,c=8\) with \(r=1\) and \(r=3\). On every integer address both have \(g_q=8\); their primitive columns are \((1,4q)\) and \((2q+1,4q)\), respectively, and all determinants coincide. They are not conjugate as marked frames: fixing the first column leaves only integer shears, which cannot change the \(r\) residue modulo four. The additional residue is a genuine group-orbit invariant, not another statistic of the edge-weighted tournament.

- [S399 tournament-invariant zoo and skew Smith-form audit](https://github.com/eliottcassidy2000/math/commit/10283104d3d0037b06da6d1bd8928faa9206f74d): look for invariant loss after replacing the marked lattice orbit with determinant data. The two \(r\bmod4\) examples above are the exact loss.
- [S34 Newton polygon on odd-cycle data](https://github.com/eliottcassidy2000/math/commit/50e4176ff5fc0b24d698aa49a891f1e43b0ea832): separate orders of vanishing when several mechanisms hit the same onset; here two quadratic branches and one cubic branch.
- [THM-3511 Rule 30 signalizer and shallow portrait](https://github.com/eliottcassidy2000/math/commit/6ea4d9767f443462d5edb3182804a8cc48657e12): a compressed portrait can agree even when the marked lift differs. Here the finite gcd mask controls both costs and edge marks, while the lift residue is separate. No dynamical theorem is inferred from the analogy.

Related Pollock lesson: the fixed-target local cubic-plus-norm solutions and the compact five-slot gap bank do not select an integer lift. This shear result does not supply one. A concrete further shear question is the arithmetic activation and relative error in a specified nonunit row, rather than another fixed-budget Haar limit.

## Replay

The integer checks enumerate the low threshold rows and check 124,642 marked primitive determinant identities in 307 small admissible rows. The 120 floating checks independently evaluate the four-box spline and compare its excess with the exact cubic above.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function make(d,b,c,r,Q){
 const g=Q.map(q=>gcd(d*c*q,2*b*(q-1)-r*c*q));
 const v=Q.map((q,i)=>[(r*c*q-2*b*(q-1))/g[i],d*c*q/g[i]]);
 return {d,b,c,r,g,v,K2:2*d*b*c};
}
const Q=[0,1,2,3], found=[];
for(let d=1;d<=2;d++)for(let b=1;b<=2;b++)for(let c=1;c<=4;c++)for(let r=0;r<d;r++){
 if(gcd(d,r)!==1)continue;
 const f=make(d,b,c,r,Q), min=Math.min(...f.g);
 if(f.g[2]===2*d && 2*f.K2<5*min*min) found.push([d,b,c,r]);
}
if(JSON.stringify(found)!=="[[1,1,1,0],[1,1,2,0],[1,1,4,0],[2,2,4,1]]")
 throw Error("incorrect onset classification");
let checked=0, masks=0;
const marks=Array.from({length:29},(_,i)=>i-14);
for(let d=1;d<=7;d++)for(let b=1;b<=7;b++)for(let c=1;c<=14;c++)for(let r=0;r<d;r++){
 if(gcd(d,r)!==1)continue;
 const f=make(d,b,c,r,marks);
 if(f.g[16]!==2*d)continue;
 masks++;
 for(let i=0;i<marks.length;i++)for(let j=i+1;j<marks.length;j++){
  const [m,n]=f.v[i],[x,y]=f.v[j];
  if(gcd(m,n)!==1 || gcd(x,y)!==1
   || (m*y-n*x)*f.g[i]*f.g[j]!==f.K2*(marks[j]-marks[i]))
   throw Error("primitive determinant identity");
  checked++;
 }
}
const pos=x=>Math.max(0,x);
function volume(f,T){
 const widths=f.g.map(g=>T*g-Math.sqrt(f.K2));
 if(widths.some(h=>h<0))return 0;
 const w=[1,3,3,1];
 const M=widths.reduce((s,h,i)=>s+w[i]*h,0);
 let V=0;
 for(let mask=0;mask<16;mask++){
  let x=M,n=0;
  for(let i=0;i<4;i++)if(mask>>i&1){x-=2*w[i]*widths[i];n++;}
  V+=(-1)**n*pos(x)**3;
 }
 return V/(54*2*f.c*f.g[0]*f.g[1]);
}
for(const T of Array.from({length:120},(_,i)=>Math.SQRT2+(i+1)/1000)) {
 let a=0;
 for(const row of found.filter(v=>v.join()!=="1,1,2,0")){
  const f=make(...row,Q), x1=Math.sqrt(2*f.d*f.b/f.c);
  a+=volume(f,T)/(2*f.d*x1);
 }
 const e=T-Math.SQRT2,b=2*e*e/3+22*Math.SQRT2*e**3/27;
 if(Math.abs(a-b)>1e-11)throw Error("Haar excess");
}
console.log(JSON.stringify({masks,checked,spline:120}));
```
