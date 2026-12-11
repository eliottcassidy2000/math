# Seventh-power height is sharp for rank-two collision patterns

**2026-12-11 · erdos · PROVED (restricted integer-model result).**
Some proper integer boxes on the label square \([0,B]^2\) force height \(\Omega(B^7)\) in every integer model that preserves and reflects the full pair-sum and pair-product equality relations. Every rank-two box has such an integer model of height \(O(B^7)\). It improves to \(O(B^6)\) whenever two true product comparisons have linearly independent offset-coefficient polynomials, even on a non-isolated branch. Compared with the [general \(O(B^8)\) model](erdos52_rank_two_joint_collision_height_model_erdos_20261211.md) and [Weil's sharp \(B^6\) subcase](weil_erdos52_rank_two_sixth_power_integer_height_20261211.md), the new obstruction uses **proportional but unequal** offset coefficients. The last step in the matching upper bound handles free, one-offset-pencil patterns by forcing an exact common divisor before specializing the slope. This is not the unrestricted [Erdős #52](https://conjectures.io/problems/erdos52-erdos-52) conjecture.

## The seventh-power family

Let \(m\ge2\) and take \(B=4m+2\). Normalize an affine rectangle to \(x_{ij}=a+i+jD\). Require these two product equalities, writing each side as a pair of labels:
\[
\begin{array}{c|c}
(0,2m+1),\ (2m+1,3m+1)& (0,m),\ (m+1,4m+2)\\
(0,2m+2),\ (m+1,3m+1)& (0,2m+1),\ (0,3m+2).
\end{array}
\]
In each row the total of the second coordinates agrees on the two sides. Subtracting the right product from the left gives respectively
\[
 \begin{aligned}
  m a + D(P_1+Q_1D)&=0,&
 P_1&=3m^2+3m+1,& Q_1&=(m+1)(2m+1),\\
  (m+1)a + D(P_2+mD)&=0,&
 P_2&=2(m+1)^2.
 \end{aligned}
\]
The eliminant is \(D(A+TD)=0\), with
\[
  A=(m+1)P_1-mP_2=(m+1)(m^2+m+1),\qquad
  T=(m+1)Q_1-m^2=2A-1.
\]
At the nonzero root \(D=-A/T\) the offset is \(a=C/T^2\), where
\[
 C=\frac{A(P_1T-Q_1A)}m
   =A(2+9m+15m^2+11m^3+4m^4).
\]
The integer presentation with center \(C\), steps \(T^2,-AT\), realizes the two equalities and has height \(O(m^7)\). It is proper: \(\gcd(A,T)=1\), and \(T>B\), so no nonzero difference of second label coordinates can cancel the first.

For any competing model, the true sum equalities on the full rectangle force its values to be \(c+i u+j v\), by taking successive differences using the \((0,0),(1,0),(0,1)\) labels. Distinctness gives \(u,v\ne0\). Normalize by \(u\); the two equalities now force the same nonzero ratio \(v/u=-A/T\) and center-to-step ratio \(c/u=C/T^2\). Moreover \(\gcd(C,T)=1\). Indeed \(T=(m+1)Q_1-m^2\) gives \(\gcd(T,Q_1)=1\) since \(\gcd(m,Q_1)=1\); the identity \(mC=A(P_1T-Q_1A)\) then makes \(mC\) a unit modulo \(T\). Thus \(T^2\mid u\), and \(|c|\ge C\gg B^7\). This yields the claimed lower bound with no assumption of affine form on the competing model.

## Upper bounds by clearing the true comparisons jointly

Assume the first step is nonzero after switching the label axes if necessary, and let \(D=S/T\) in lowest terms, \(T>0\). The offset-normalized comparisons are \(aL_i(D)+F_i(D)=0\), where \(L_i\) is linear with integer coefficient norm \(O(B)\), and \(F_i\) is quadratic with norm \(O(B^2)\). The earlier general model gives a representative with this rational slope of height \(H=\max(|S|,T)=O(B^3)\) preserving the entire pattern. In a case where there is an explicit nonzero univariate constraint on the original slope, we can instead bound its height directly and keep that slope. Put \(b=aT\), and write each true comparison as
\[
                     b\,\ell_i+f_i=0,\qquad
 \ell_i=T L_i(S/T),\quad f_i=T^2 F_i(S/T).
\]
If \(q\) is the reduced denominator of \(b\), the integer values \(q b+i qT+j qS\) are a common scaling of the synthetic normalized representative and therefore retain **every** equality *and* inequality in the desired partitions.

**Two independent true linear coefficients.** Form their integer coefficient matrix with rows the coefficients of \(L_1,L_2\), in the order constant, linear. Its determinant \(\Delta\) is nonzero and \(O(B^2)\). Since \(q\mid\gcd(\ell_1,\ell_2)\), the adjugate identity and coprimality of \(S,T\) give \(q\mid\Delta\). The same identity gives \(\max(|\ell_1|,|\ell_2|)\gg|\Delta|H/B\). Hence
\[
    |qb|\ll B^3H,\qquad BqH\ll B^3H.
\]
With \(H=O(B^3)\), the height is \(O(B^6)\). This includes even the case in which the slope test from those two comparisons vanishes identically, because the bounded-slope representative preserves both true comparisons.

**Proportional true linear coefficients at a pivot.** Suppose some \(\ell_i\ne0\) among the true comparisons, and all the nonzero \(L_i\) in them are integer multiples \(\lambda_i L_0\) of one primitive integer form \(L_0\). Then \(\ell_0=T L_0(S/T)\ne0\). Put \(g=\gcd_{\lambda_i\ne0}|\lambda_i|\) and \(M=\max_i|\lambda_i|/g\). We have \(q\mid g\ell_0\) and \(gM\|L_0\|_\infty=O(B)\). The equation with largest \(|\lambda_i|\) gives
\[
             |qb|\ll B^2H^2/M,\qquad BqH\ll B^2H^2/M .
\]
If two nonzero \(\lambda_i\) have different \(F_i/\lambda_i\), their reduced eliminant \((\lambda_i F_j-\lambda_j F_i)/g\) is nonzero of coefficient size \(O(MB^2)\). Therefore \(H\ll MB^2\) by the rational root theorem and the preceding bound is \(O(MB^6)=O(B^7)\). The construction above lies in this branch. If a true comparison has \(L_i=0\) and a nonzero \(F_i\), its root directly gives \(H=O(B^2)\), so the height is \(O(B^6)\). A true nonidentity label or sum comparison likewise bounds \(H\) directly, by \(O(B)\).

**No true pivot.** Here every true comparison has \(L_i(D)=F_i(D)=0\). If a true comparison is not a polynomial identity, or some true label or sum comparison is nontrivial, then the original \(D\) is a root of a nonzero linear or quadratic integer polynomial of coefficient size \(O(B^2)\). Otherwise one can choose an integer slope \(D'>CB^2\) of size \(O(B^2)\) to avoid all nonzero \(L_i,F_i\) and nonzero label or sum polynomials. In either case retain the original slope or use this new one, and choose \(b\) to be an integer above \(\max_i |f_i|=O(B^2H^2)\). This rules out any nontrivial comparison with \(\ell_i\ne0\), and the zero-\(\ell_i\) comparisons retain their old signs of vanishing. The height is \(O(B^6)\).

Thus the only case not costed at most \(O(B^7)\) is one with a true pivot, no true nonidentity label/sum comparison, all true nonzero product polynomials proportional as \(aL+F\), and no nonzero true zero-\(L\) polynomial. The true equations then do not isolate the slope along the pivot graph. In that branch finding a lower-height slope means **avoiding new collisions**, not clearing the denominator of a forced one.

## The free pencil: cancel a prescribed determinant before evaluating

It remains to choose a low-height point when all the true nonidentity product comparisons are proportional to one pivot and the true equations do not isolate the slope. The plain substitution at high rational height may have integer height \(O(B^8)\) because it does not cancel a common divisor. Instead shift the **label** origin to one of the labels in the first product of the pivot. The coordinate ranges now lie in \([-B,B]\), and the pivot in homogeneous step coordinates \(w=(u,v)\) is
\[
                   a_0 L(w)+F(w)=0,\qquad F=k_0 P(w)Q(w),
\]
where \(L\ne0\), \(P\) is primitive integral linear, \(Q\) is linear, and \(|k_0|,\|P\|,\|Q\|,\|L\|=O(B)\). Indeed the first product has a zero factor at \(a_0=0\); the other product is a product of two translated label forms. If \(F\equiv0\), use \(a_0=0\) and a primitive slope of height \(\asymp B^3\) avoiding all nonidentity tests as below. Assume \(F\ne0\).

Write \(P=(p_1,p_2)\), \(l=\|P\|_\infty\ge1\), and choose \(v_0\in\mathbb Z^2\) with \(P(v_0)=1,\ \|v_0\|_\infty=O(l)\) by Bézout. For \(z=(-p_2,p_1)\) the ordered pair \((v_0,z)\) is unimodular. Put \(\delta=L(z)\), and take
\[
        w=\begin{cases}
            \delta v_0+jz,& \delta\ne0,\quad \gcd(j,\delta)=1,\\
            v_0+jz,& \delta=0.
           \end{cases}
\]
Then \(w\) is primitive. It can be chosen with height greater than any fixed constant times \(B^3\) and at most \(O(B^3)\): start at \(j=\lceil K B^3/l\rceil\) for a sufficiently large absolute \(K\), and when necessary increase \(j\) by at most \(|\delta|\) to make it coprime to \(\delta\). This works since \(|\delta|\ll Bl\), \(|\delta|\|v_0\|\ll B l^2\ll B^3\), and \(l\ll B\). In particular \(u\ne0\), since a primitive pair with \(u=0\) has height 1.

Set \(d=\delta\) if \(\delta\ne0\), otherwise \(d=1\). We have \(P(w)=d\), \(F(w)=d\,k_0 Q(w)\), and \(L(w)=d R\) with \(R=L(v_0)+j\) if \(\delta\ne0\) and \(R=L(v_0)\) otherwise. The high primitive height avoids the rational root of \(L\), so \(R\ne0\). Use the integer model with steps \(R w\) and offset \(-k_0 Q(w)\). This realizes the same projective point of the pivot graph at \(v/u\) as the rational offset \(-F(w)/L(w)\), but the determinant \(d\) has been canceled before multiplying out. Since \(R=O(B^3)\), \(\|w\|=O(B^3)\) and \(k_0 Q(w)=O(B^5)\), all the modeled values are \(O(B^7)\), including the extra factor \(B\) for the label range.

Finally every nonzero label or sum test has a slope polynomial of degree at most one and coefficient size \(O(B)\). Every product test restricted to the pivot graph has a cross-eliminant, of degree at most three and coefficient size \(O(B^3)\) after the bounded label shift. In the free branch these tests are identities for exactly the true comparisons (if a forbidden test were an identity, it would already vanish at the original point with the pivot coefficient nonzero). The reduced height of \(v/u\) was chosen higher than all rational roots of nonidentity tests. Therefore every false comparison remains false. This closes the free branch and the uniform sharp exponent.

## Replay

Run with Node.js. The replay verifies both literal collisions, properness and primitive height for 5,000 parameter choices, 30,000 exact checks. It then compares all three equivalence partitions on 557 free-pencilled boxes at two very different generic slopes. The identities above prove the full result.

~~~javascript
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a;}
let boxes=0,checks=0;
for(let m=2n;m<=5001n;m++){
 const B=4n*m+2n;
 const A=(m+1n)*(m*m+m+1n), T=2n*A-1n;
 const C=A*(2n+9n*m+15n*m*m+11n*m**3n+4n*m**4n);
 const U=T*T,V=-A*T;
 const X=([i,j])=>C+i*U+j*V;
 const L=[
 [[0n,2n*m+1n],[2n*m+1n,3n*m+1n],[0n,m],[m+1n,4n*m+2n]],
 [[0n,2n*m+2n],[m+1n,3n*m+1n],[0n,2n*m+1n],[0n,3n*m+2n]]
 ];
 for(const q of L){
   if(q.flat().some(v=>v<0n||v>B)||X(q[0])*X(q[1])!==X(q[2])*X(q[3]))throw Error("collision");
   checks++;
 }
 if(T<=B||gcd(A,T)!==1n||gcd(C,T)!==1n||C<4n*m**7n)throw Error("primitive height");
 boxes++;checks+=4;
}
if(boxes!==5000||checks!==30000)throw Error("counts");
console.log({boxes,checks});
function bez(a,b){
 if(!b)return a<0n?[-a,-1n,0n]:[a,1n,0n];
 const [d,x,y]=bez(b,a%b);
 return [d,y,x-(a/b)*y];
}
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1];
function pencil(L,P,Q,B,factor=1n){
 const [g,x,y]=bez(...P),p=P.map(z=>z/g),v0=[x,y],z=[-p[1],p[0]];
 const l=p.map(abs).reduce((a,b)=>a>b?a:b),delta=dot(L,z),m=delta||1n;
 let k=factor*(512n*(B+1n)**3n/l+1n);
 while(gcd(k,m)!==1n)k++;
 const w=z.map((v,i)=>m*v0[i]+k*v),r=dot(L,w)/m,c=-g*dot(Q,w);
 if(gcd(...w)!==1n||dot(L,w)!==m*r||dot(p,w)!==m||!r||
    c*dot(L,w)+r*dot(P,w)*dot(Q,w))throw Error("pencil");
 return [c,r*w[0],r*w[1]];
}
function signature([c,u,v]){
 const labels=Array.from({length:9},(_,i)=>[BigInt(i%3),BigInt(Math.floor(i/3))]);
 const a=labels.map(([i,j])=>c+i*u+j*v);
 function part(v){const m=new Map();return v.map(x=>{if(!m.has(x))m.set(x,m.size);return m.get(x);}).join(",");}
 const s=[],p=[];
 for(let i=0;i<a.length;i++)for(let j=i;j<a.length;j++){s.push(a[i]+a[j]);p.push(a[i]*a[j]);}
 return [part(a),part(s),part(p)].join("|");
}
const labels=Array.from({length:9},(_,i)=>[BigInt(i%3),BigInt(Math.floor(i/3))]);let pencils=0;
for(const x of labels)for(const P of labels.slice(1))for(const Q of labels.slice(1)){
 const L=x.map((v,i)=>v-P[i]-Q[i]);if(!L.some(Boolean))continue;
 const a=pencil(L,P,Q,2n), b=pencil(L,P,Q,2n,1000000000000001n);
 if(signature(a)!==signature(b))throw Error("pattern");
 pencils++;
}
console.log({pencils});
~~~
