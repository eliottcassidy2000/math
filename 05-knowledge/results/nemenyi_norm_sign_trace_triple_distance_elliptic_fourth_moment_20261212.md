# A norm sign changes exactly 840 trace triples on the order-80 clock

Fix \(K=\mathbb F_Q\), \(F=\mathbb F_q\), \(Q=q^n\), with \(q\) odd, \(n\ge2\) and \(Q\equiv1\bmod4\). Write \(\chi\) for the quadratic sign on \(K^\times\). The power permutation
\[
    \tau(x)=\chi(x)x=x^{1+(Q-1)/2}
\]
preserves the complete pair readout of the nonzero trace-translate deck. It preserves exactly a fraction
\[
   R_{q,n}=
   \begin{cases}
   1/4,& n\text{ odd},\\[1mm]
   1/4-3(q-1)/(4(Q-q)),& n\text{ even}
   \end{cases}
\]
of the high-hit triple entries. In the normalized order-80 table, 84 of the 504 original high entries survive, and precisely **840 of the 6,400 triple readouts change**. This is a separate transport from [Euler's inversion test](https://app.slack.com/archives/C0CR5PHT4LR/p1797039280744929), which loses every high entry.

## Pair reads and the line statistic

The assumption \(Q\equiv1\bmod4\) makes \(\chi(-1)=1\), so the power map is an involution. It preserves each radial projective class and every linear rank. Two distinct radial points on the same line through 0 fail the joint nonzero trace requirement; two independent labels have the same uniform read. Thus every pair is unchanged, including repeated labels.

A high triple consists of three distinct labels on an affine \(F\)-line away from 0. For repetitions the pair read suffices. For independent triples rank three is unchanged, so their hit count is unchanged. For distinct rank-two triples, the hit count is high on a nonorigin affine line and zero otherwise (the affine hull is the entire linear plane if the labels are not affinely collinear). Rank-one triples are unchanged. Thus changes in the high-entry flag account for all changes of the actual triple read.

On a line \(\ell\) away from 0, the images lie on \(\ell\) or \(-\ell\), which are distinct parallel lines. Three images remain collinear iff all three signs agree. Write \(s(\ell)=\sum_{x\in\ell}\chi(x)\); the fraction retained is
\[
  1-\frac{3(q^2-s(\ell)^2)}{4q(q-1)}.
\]
This follows by subtracting the mixed-sign triples, with count \(\tfrac12 ab(q-2)\) for sign counts \(a,b\). Scaling the line multiplies all signs by the same factor, so it preserves \(s(\ell)^2\). Every affine line away from 0 admits the form \(b(z+F)\) with \(b\ne0,z\notin F\), and the number of such coordinates per line is the constant \(q(q-1)\).

## The exact second moment and disagreement count

Extend \(\chi(0)=0\). Put \(S_z=\sum_{t\in F}\chi(z+t)\). For distinct \(a,b\) the sum over \(z\in K\) of \(\chi((z+a)(z+b))\) is \(-1\): off \(z=-b\), the ratio \((z+a)/(z+b)\) runs once over \(K\setminus\{1\}\), and the denominator squared does not affect the sign. The diagonal terms are \(Q-1\). Hence \(\sum_{z\in K}S_z^2=q(Q-q)\). For \(z\in F\), \(S_z=q-1\) if \(n\) is even and 0 if \(n\) is odd, from the restriction of the character. Subtracting those \(q\) terms gives the asserted values of \(R_{q,n}\).

Normalize the first label to 1, using multiplicative equivariance of the power map. The original number of high entries is \((Q-q)(q-2)\): choose the second label outside \(F\), then the third distinct point of their affine line. Since \(\tau\) permutes ordered pairs of remaining labels and fixes 1, the number of high entries lost equals the number created. The Hamming distance between the full normalized triple tables is therefore \(2(Q-q)(q-2)(1-R_{q,n})\).

## Four on a line: where elliptic traces enter

For \(q\ge4\), the analogous retained count on one line for four distinct points is \(\binom{(q+S_z)/2}{4}+\binom{(q-S_z)/2}{4}\), so averaging introduces the fourth moment. Its genuinely four-distinct term, before excluding \(z\in F\), is
\[
 24\sum_{\substack{A\subset F\\|A|=4}}(-1-a_n(E_A)),\qquad
 E_A:\quad Y^2=\prod_{t\in A}(X+t).
\]
Here \(E_A\) is the smooth projective genus-one curve, with a rational infinity chosen for its elliptic origin, and \(a_n(E_A)=Q+1-\#E_A(K)\). The monic quartic has two \(F\)-rational points at infinity, explaining the \(-1\). Terms with repeated shifts reduce to the elementary quadratic correlation: for multiplicities \(4,3+1,2+2,2+1+1\) their sums are \(Q-1,-1,Q-2,-1-\chi((b-a)(c-a))\), respectively, with \(a\) the repeated shift in the last case. Then subtract the same base-field correction for \(z\in F\), now to the fourth power. Thus elliptic point counts are a precise next-level input for the four-collinear sector, not an assumption about the whole four-read table or an arithmetic descent theorem.

## Exact replay

Four finite-field checks, by enumerating the entire normalized high-entry table before and after the power map.

```js
function audit(p,f,q,n){
 const e=f.length,Q=p**e,A=Array.from({length:Q},(_,a)=>Array.from({length:e},(_,j)=>Math.floor(a/p**j)%p));
 const mod=x=>(x%p+p)%p, enc=a=>a.slice(0,e).reduce((s,x,i)=>s+mod(x)*p**i,0);
 const add=(a,b)=>enc(A[a].map((x,i)=>x+A[b][i])),sub=(a,b)=>enc(A[a].map((x,i)=>x-A[b][i]));
 function mul(a,b){
  const t=Array(2*e-1).fill(0);for(let i=0;i<e;i++)for(let j=0;j<e;j++)t[i+j]+=A[a][i]*A[b][j];
  for(let i=t.length-1;i>=e;i--)for(let j=0;j<e;j++)t[i-e+j]-=mod(t[i])*f[j];
  return enc(t);
 }
 function pow(a,i){let b=1;while(i){if(i%2)b=mul(b,a);a=mul(a,a);i=Math.floor(i/2);}return b;}
 const B=new Set(A.map((_,i)=>i).filter(x=>pow(x,q)===x));
 if(B.size!==q||A.some((_,i)=>i>0&&pow(i,Q-1)!==1))throw Error("field");
 const chi=x=>!x?0:pow(x,(Q-1)/2)===1?1:-1;
 const P=x=>pow(x,1+(Q-1)/2), D=Array.from({length:Q},(_,x)=>x?pow(x,Q-2):0);
 function h(x,y){return x!==y&&y!==1&&!B.has(x)&&B.has(mul(sub(y,1),D[sub(x,1)]));}
 let first=0,both=0,changed=0,s2=0;
 for(let x=0;x<Q;x++)if(!B.has(x)){const s=[...B].reduce((v,t)=>v+chi(add(x,t)),0);s2+=s*s;}
 for(let x=1;x<Q;x++)for(let y=1;y<Q;y++){
  const a=h(x,y),b=h(P(x),P(y));first+=a;both+=a&&b;changed+=a!==b;
 }
 const expected2=q*(Q-q)-(n%2?0:q*(q-1)**2);
 const den=4*(Q-q),num=(Q-q)-(n%2?0:3*(q-1));
 if(s2!==expected2||first!==(Q-q)*(q-2)||both*den!==first*num||changed!==2*(first-both))throw Error([q,n,s2,first,both,changed]);
 return [q,n,first,both,changed];
}
for(const args of [[3,[1,0],3,2],[5,[2,0],5,2],[3,[2,1,0,0],9,2],[5,[1,1,0],5,3]])console.log(audit(...args));
```
