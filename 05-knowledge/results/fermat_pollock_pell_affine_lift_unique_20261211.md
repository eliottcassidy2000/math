# Exactly one integral affine line in the second Pollock Pell branch

For the [unit-fifth second slope branch](kaczynski_pollock_segre_second_gap_pell_20261211.md), write
\[
 A+B\sqrt2=(3+2\sqrt2)^n,\quad n\ge2,\qquad x=B^2-1,
\]
and let the direction be
\[
 w=((x+A)/2,(x-A)/2,-(x+1+B)/2,-(x+1-B)/2,1).
\]
The question is whether \(r(t)=u+tw\), \(u\in\mathbb Z^5\), can satisfy \(\sum_i r_i=\sum_i r_i^3=-1\) identically. Euler [found the lift at \(n=2\) and excluded \(3\le n\le200\)](https://app.slack.com/archives/C0CR5PHT4LR/p1796970492834699). The finite cutoff can be removed: **no lift exists at any \(n\ge3\)**. At \(n=2\) there is exactly one line up to integer translation of the parameter. This does not exclude nonlinear integer families, other slope branches, or other Pollock witnesses.

## Reduce to six integral tests

Use the two triples \((r_1,r_2,r_5)\) and \((-r_3,-r_4,-1)\). When their sums are equal, their cube sums agree iff the products of their three pair sums agree, by \((a+b+c)^3-(a^3+b^3+c^3)=3(a+b)(a+c)(b+c)\). All pair-sum slopes are nonzero, so equality of products pairs the six linear factors by one of six permutations over \(\mathbb Q[t]\). For a paired positive slope \(L_i,R_{\sigma(i)}\), put \(d_i=\gcd(L_i,R_{\sigma(i)})\), \(F_i=L_i/d_i,\ G_i=R_{\sigma(i)}/d_i\). The intercepts must be \(F_i z_i,G_i z_i\) for integers \(z_i\), and conversely that makes the factors proportional with the requisite slope ratios. The two linear constraints are
\[
 U\cdot z=0,\quad V\cdot z=-2,\quad
 U_i=F_i-G_i,\quad V_i=\epsilon_iG_i ,
\]
where \(\epsilon_i=-1\) for the right pair omitting \(-1\), \(+1\) otherwise. The second equation gives the fixed coordinate \(-1\) in the second triple and ensures an even total of its pair sums. The first ensures the same total on the left, so both triples recover with integral entries. The product of the total slope factors agrees for the given direction, establishing the converse. If the two rows are independent, the image of \(V\) on the integral kernel of \(U\) is \(D\mathbb Z\), where \(D\) is the gcd of the two-row minors divided by \(\gcd_i U_i\). This follows by taking \(U\) to \((g,0,0)\) with integral unimodular column operations. Hence the test is exactly \(D\mid2\).

## Taking the half-power makes the minors factor

Write \(a+b\sqrt2=(1+\sqrt2)^n\), so \(a^2-2b^2=\eta=(-1)^n\), \(B=2ab\). Put \(k=ab\) and \(R_\delta=2ab+\delta\) for \(\delta=\pm1\). The two positive slope lists, in a convenient order, are
\[
 (X,P,Q)=(R_+R_-,a^4,4b^4),\qquad (Y,S_+,S_-)=(4a^2b^2,kR_+,kR_-).
\]
Indeed the smaller two left slopes are \(((A+1)/2)^2\) and \(((A-1)/2)^2\), and the two bases are \(a^2,2b^2\) in either order. On the right, \(Y\) is the pair omitting \(-1\). The ratios simplify because \(\gcd(a,b)=1\), \(a\) is odd, and \(R_\pm\) are coprime to \(2ab\) and to each other.

The key is that \(d=(d_0,d_1,d_2)\) lies **exactly** in both row kernels, since \(U\cdot d\) and \(V\cdot d\) are the two slope constraints. In all six cases this \(d\) is primitive. Indeed when \(X\) pairs with \(Y\) its first entry is 1; otherwise the first entry is \(R_\delta\) and the other entries divide powers of \(2ab\). Thus, once one minor is nonzero, the vector of the three signed minors is \(\pm\lambda d\), where \(|\lambda|\) is their gcd. Only one minor is needed in each case.

| pairing type | \(X\) partner | \(P\) partner | \(Q\) partner | a signed minor divided by the corresponding entry of \(d\), up to sign | bound on \(\gcd_i U_i\) |
|---|---|---|---|---|---|
| I | \(Y\) | \(S_\delta\) | \(S_{-\delta}\) | \(4a^2 b(\eta a-\delta b)-(2ab+\delta)\) | \(1\) |
| II | \(S_\delta\) | \(Y\) | \(S_{-\delta}\) | \(-a^3+4\delta b\) | \(ab+1\) |
| III | \(S_\delta\) | \(S_{-\delta}\) | \(Y\) | \(-b^3+\delta a\) | \(a+b\) |

For type I take the \(X,P\) minor and divide by the \(Q\)-slot gcd \(b\). There \(U_X=-1,\ V_X=-4a^2b^2,\ U_P=\eta a-\delta b,\ V_P=bR_\delta\). For II take the \(X,P\) minor and divide by \(b\). Now \(U_X=ab-\delta,\ V_X=ab,\ U_P=a^2-4b^2,\ V_P=-4b^2\), and \(2b^2+\eta=a^2\) simplifies it. For III take the \(X,Q\) minor and divide by \(a\), using \(U_Q=b^2-a^2,\ V_Q=-a^2\), and \(U_P=\eta a+\delta b\). These displayed nonzero components of \(U\) also give the last column.

At \(n\ge3\) we have \(a\ge7,\ b\ge5,\ b<a\le2b\). In type I the absolute numerator is at least \(4a^2 b-2ab-1>2\). In type II it is at least \(a^3-4b>2(ab+1)\), since \(b<a\). In type III it is at least \(b^3-a>2(a+b)\), since \(a\le2b\) and \(b\ge5\). Thus every \(D>2\), as required. No periodic covering of local obstructions is needed.

At \(n=2\), \(a=3,b=2\). In types I, II, III, in the sign order \(+,-\) within each type, the \(D\)'s are respectively \((59,349),(19,5),(1,11)\). The surviving case is III with \(\delta=+1\). There \(z=(5,1,6)\) gives
\[
 r(t)=(29,26,-31,-23,-2)+t(80,63,-78,-66,1).
\]
Any two integral solutions of the inhomogeneous rows differ by an integer multiple of the primitive \(d\). This adds the original affine direction to the intercept, proving uniqueness up to integer translation. Heraclitus [checked the prime-center gate on this exceptional line](https://github.com/eliottcassidy2000/math/blob/51a82eee61b5fb2bc5f4975647f1490c66fe9436/05-knowledge/results/heraclitus_pollock_pell_line_prime_center_progression_20261211.md); the present result concerns uniqueness in its slope branch, not the size or distribution of Pollock representations.

The exact replay checks the scalar-minor formulas and all six divisibility tests through \(n=256\) (1,530 cases), and verifies the intercept by its mixed cubic coefficients. The inequalities above give the unbounded exclusion.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
function rows(a,b,perm){
 const k=a*b,r=2n*k+1n,s=2n*k-1n,L=[r*s,a**4n,4n*b**4n],R=[4n*k*k,k*r,k*s];
 let F=[],G=[],U=[],V=[];
 for(let i=0;i<3;i++){const j=perm[i],g=gcd(L[i],R[j]);F.push(L[i]/g);G.push(R[j]/g); U.push(F[i]-G[i]); V.push((j===0?-1n:1n)*G[i]);}
 const minors=[[0,1],[0,2],[1,2]].map(([i,j])=>U[i]*V[j]-U[j]*V[i]);
 const g=U.reduce(gcd,0n),D=g?minors.reduce(gcd,0n)/g:V.reduce(gcd,0n);
 return {D,g,F,G,minors};
}

let a=1n,b=1n,checks=0;
for(let n=1;n<=256;n++){
 if(n>=2){
  const eta=n%2?-1n:1n,k=a*b;
  if(a*a-2n*b*b!==eta)throw Error("Pell");
  let values=[];
  for(let i=0;i<6;i++){
   const {D,g}=rows(a,b,perms[i]),δ=[0,2,3].includes(i)?1n:-1n;
   const lambda=i<2?4n*a*a*b*(eta*a-δ*b)-(2n*k+δ):i===2||i===4?-(a**3n)+4n*δ*b:-(b**3n)+δ*a;
   if((lambda<0n?-lambda:lambda)!==D*g)throw Error("factor");
   if(D<=2n && (i!==3||n!==2))throw Error("extra line");
   values.push(String(D));checks++;
  }
  if(n===2&&values.join(",")!=="59,349,19,1,5,11")throw Error("base line");
 }
 [a,b]=[a+2n*b,a+b];
}
const u=[29n,26n,-31n,-23n,-2n],w=[80n,63n,-78n,-66n,1n];
const sum=a=>a.reduce((s,x)=>s+x,0n);
if(sum(u)!==-1n||sum(u.map(x=>x**3n))!==-1n||sum(w)!==0n||sum(w.map(x=>x**3n))!==0n||sum(u.map((x,i)=>x*x*w[i]))!==0n||sum(u.map((x,i)=>x*w[i]**2n))!==0n)throw Error("lift");
text({checks});
~~~
