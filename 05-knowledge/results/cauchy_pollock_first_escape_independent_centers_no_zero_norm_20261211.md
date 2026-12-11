# The first-escape Pollock bank has no anchored, mirror, or zero-norm independent-center charts

For the odd bank \(N=5T(m)+mD/2\), with \(T(x)=(x^3-x)/6\), \(D\asymp m^{2/3}\), \(m\) prime and \(m\equiv3\bmod8\), \(D\equiv12\bmod16\), fix \(0<\rho<1/\sqrt 2\). Use five integer arguments within \(\rho\sqrt m\) of \(m\). These hypotheses include the project's eligible prime bank. For a pair chart write the five offsets as
\[
 a,\ s-a,\ c,\ t-c,\ -s-t-q,
\]
so the two (possibly half-integral) centers are \(m+s/2,m+t/2\) and the total index deficit is \(q\). Every witness has \(q=0\) or \(1\). We prove:

1. Neither pair can be anchored at \(m\). Nor can their two centers be mirrors about \(m\), even when neither is anchored.
2. Every witness with distinct entries uses a nonzero value of the quadratic norm in the independent-center reduction, throughout this box. In particular no additional exceptional line appears when shifts exceed \(o(m^{1/3})\).
3. In the first escape lane \(q=1\), the cubic quotient \(h=(\sum r_i^3+1)/(3m)\) is necessarily nonzero, for **any** five-slot witness (no pair assumption). More precisely, in the two lanes the necessary quotient classes modulo 16 are respectively \(\{0,6,8,14\}\) and \(\{2,4,10,12\}\).

This extends the [narrow-box independent-center obstruction](pollock_two_center_narrow_box_quadratic_norm_obstruction_20261211.md), which treated sum deficit zero and used \(s,t=o(m^{1/3})\) to dispose of its zero norm. It does not exclude unrestricted independent centers or prove Pollock.

## Exact cut between the two deficit lanes

Let \(r_i\) be the five offsets, \(A_2=\sum r_i^2\), \(A_3=\sum r_i^3\), \(q=-\sum r_i\). Expansion gives \(A_3+q=3mh\) and \(D=A_2-mq+h\), with \(h\) an integer. If \(q<0\), the positive linear term alone exceeds the bank residual, since the nonlinear remainder is \(\sum r_i^2(3m+r_i)/6\ge0\). If \(q\ge2\), monotonically increase some offsets in the box until their sum is \(-2\). For box radius \(W=\lfloor\rho\sqrt m\rfloor>2\), the sum of squares on that slice is at most \(4W^2+4\): at an extreme point at least four offsets are endpoints and their sum must be zero. Even the increased tuple has excess at most \((-1+2\rho^2)m^2+O_\rho(m^{3/2})<0\). This leaves \(q=0,1\).

For a fast exclusion of \(q=1,h=0\), suppose \(\sum r_i=\sum r_i^3=-1\). The cube of an odd residue equals itself mod 8 and that of an even residue vanishes, so the even offsets sum to zero mod 8. If exactly three offsets are odd, the two evens are opposite mod 8 and their squared sum is zero mod 8. The one-odd and five-odd cases give 1 or 5 mod 8. Thus \(A_2\in\{1,3,5\}\bmod8\). But \(D+m\equiv7\bmod8\) in the bank. In particular this bank rejects *every* zero-quotient affine line in the first escape lane, including the previously constructed Fibonacci lines at their other progression. Exhaustive mod-16 residue reduction using \(\sum r_i=-q\), \(D=A_2-mq+h\), \(A_3+q=3mh\), for \(m=3,11\bmod16\), gives the two reported classes, hence disjoint \(h\bmod8\) supports. This computation is an exact residue check, not a claim of integral lifting.

## A factor of a zero norm cannot wrap around the prime

Use doubled pair radii \(r=2a-s,\ z=2c-t\), and let \(L=s+t\). For \(q=0,1\) the identity is
\[
 s r^2+t z^2=K,\qquad K=L[(L+2q)^2+st]+4mh. \tag{1}
\]
Indeed \(4(A_3+q)/3=s r^2+t z^2-L[(L+2q)^2+st]\). The general expression for \(K\) has the extra term \(4(q^3-q)/3\), which vanishes precisely here (and at \(q=-1\)).

If \(s=0,t\ne0\), then modulo \(m\), (1) forces \(z^2=(t+2q)^2\). All roots have magnitude \(O(\sqrt m)\), so the factorization of the difference of squares makes this an exact integer equality, and \(h=0\). If \(t=0,s\ne0\) the argument is symmetric. With \(q=1\) this is already impossible; with \(q=0\) it gives \(D/2=(r/2)^2+t^2\), impossible at \(D/2\equiv6\bmod8\). The case \(s=t=0\) gives \(h=0\) directly and for \(q=0\) again requires a sum of two squares equal to \(D/2\). If \(s=-t\ne0\), (1) similarly gives \(r^2=z^2\) over the integers and \(h=0\); the \(q=0\) case gives \(D=s^2+r^2\), impossible mod 16.

Now suppose \(s,t,L\ne0\) and both radii are nonzero. If \(K=0\), the shifts have opposite signs and after swapping pairs may be written \(s=d u^2,t=-d w^2\) for coprime positive \(u,w\) and \(d>0\), because their negative ratio is a rational square. The expression in (1) before \(4mh\) factors as
\[
 L(L+2q-duw)(L+2q+duw).
\]
Every factor is \(O_\rho(\sqrt m)\): use \(duw\le \max(|s|,|t|)\). The prime \(m\) divides the product, so one factor is exactly zero, even where the product's overall size is much larger than \(m\). This forces \(h=0\), impossible if \(q=1\). When \(q=0\) and \(L\ne0\), it gives \(u^2-w^2=\pm uw\), with no nonzero rational ratio (discriminant 5). This eliminates the entire zero-norm channel for distinct arguments. In the other dyadic banks where \(q=1,h=0\) is allowed, the same factorization reduces its zero-norm direction to \(d(u^2-w^2\pm uw)=-2\), a genuine golden norm, not a generic cubic-size condition.

## Uniform finite height consequence

Restrict the doubled center shifts by \(|s|,|t|\le U\le2\rho\sqrt m\). From the actual paired radii and (1), \(|h|\ll_\rho(1+UR^2)/m\) with \(R=\rho\sqrt m\). For each \(s,t,q,h\), \(K\ne0\); the norm equation
\[
 (sr)^2-(-st)z^2=sK
\]
has \(m^{o(1)}\) bounded solutions uniformly. As in the earlier narrow-box count, if the discriminant is a square one factors; otherwise each solution is a generator of an ideal dividing \((sK)\) in the quadratic field (strip square factors of the discriminant). Each rational prime has at most two prime ideals above it, so the number of ideal divisors is \(m^{o(1)}\). The bounded embeddings allow \(O(\log m)\) real unit multiples, uniformly, since the positive fundamental unit is at least \((1+\sqrt5)/2\); imaginary quadratic unit groups have bounded size. Thus at most \(O_{\rho,\epsilon}(m^\epsilon U^2(1+U))\) possible defects occur in either lane over both independent centers of this size. For \(U\le m^{2/9-\epsilon_0}\) the coverage is power-small relative to the bank, including the first nonzero deficit lane. The estimate is not meant to be sharp for \(q=0\), which has separate fixed-sum bounds. Three finite exact q=1 fixture witnesses in a broader mod-16 bank illustrate that these are exclusions of marked axes and narrow slices, not a claim that the first escape lane is empty.

## Three transfers from old sessions

- [THM-1800 binary forms and tournaments](https://github.com/eliottcassidy2000/math/commit/d5d2b15a500910dd924a53a1d09aabc828951723) suggested keeping the discriminant and its rational splitting separately from the ordered pair marks. Here a square ratio splits the norm-zero expression, while the residual golden factor is irreducible over \(\mathbb Q\).
- [S90v Paley-prime register](https://github.com/eliottcassidy2000/math/commit/f6a518035815818dc06236c7f3583731923054c4) suggested reading a cheap residue layer before any norm count. Here it is the dyadic sign/cube comparison, and the older Paley heuristic plays no role in the calculation.
- [September zero-beta boundary and complementary units](https://github.com/eliottcassidy2000/math/commit/b6fddf843d7624dff23274c94c9b28ae2e63712b) suggested resolving the degenerate fiber first instead of bounding it by a generic norm argument.

The useful next target is an exact, nonzero-norm construction in \(q=1\) with visibly moving independent centers, not another local lift of the anchored or cubic-zero chart.

## Replay

The replay checks 262,144 dyadic configurations, over ten million paired identities and degenerate candidates, 34,515 golden-factor controls, and three valid nonzero-quotient illustrative fixtures. Its small-prime fixtures use the two dyadic bank congruences, not the full fixed CRT progression.

```js
const mod=(a,p)=>(a%p+p)%p;
let congr=0, pairs=0, hits=[0,0], diagnostics=0;
for(const m of [3,11])for(const q of [0,1]){
 const seen=new Set();
 for(let a=0;a<16;a++)for(let b=0;b<16;b++)for(let c=0;c<16;c++)for(let d=0;d<16;d++){
  const xs=[a,b,c,d,mod(-q-a-b-c-d,16)];
  const A=xs.reduce((s,x)=>s+x*x,0), C=xs.reduce((s,x)=>s+x*x*x,0);
  const h=mod(12+m*q-A,16);
  if(mod(C+q-3*m*h,16)===0)seen.add(h);
  congr++;
 }
 if([...seen].sort((a,b)=>a-b).join()!==(q?"2,4,10,12":"0,6,8,14"))throw Error("dyadic");
}
for(const m of [83,139,211,283,419,571,739,1019]){
 if(m%8!==3)throw Error("fixture class");
 const R=Math.floor(.707*Math.sqrt(m));
 for(const q of [0,1])for(let a=-R;a<=R;a++)for(let b=-R;b<=R;b++)
 for(let c=-R;c<=R;c++)for(let d=-R;d<=R;d++){
  const s=a+b,t=c+d,r=a-b,z=c-d,w=-s-t-q;
  if(Math.abs(w)>R)continue;
  const A=a*a+b*b+c*c+d*d+w*w, C=a**3+b**3+c**3+d**3+w**3;
  const L=s+t,U=L*((L+2*q)**2+s*t);
  if(3*(s*r*r+t*z*z-U)!==4*(C+q))throw Error("norm identity");
  pairs++;
  if((C+q)%(3*m))continue;
  const h=(C+q)/(3*m),D=A-m*q+h;
  if(D<=0||D>=m||mod(D,16)!==12)continue;
  if(s===0||t===0||s===-t)throw Error("anchored axis");
  if(r&&z&&s*r*r+t*z*z===0)throw Error("zero norm");
  if(q===1&&h===0)throw Error("zero quotient");
  hits[q]++;
 }
}
for(let a=1;a<=35;a++)for(let b=1;b<=35;b++){
 const gcd=(a,b)=>b?gcd(b,a%b):a;if(gcd(a,b)!==1)continue;
 for(const q of [-1,0,1])for(let d=1;d<=15;d++){
  const s=d*a*a,t=-d*b*b,S=s+t;
  if((S+2*q-d*a*b)*(S+2*q+d*a*b)!==(S+2*q)**2+s*t)throw Error("golden factors");
  if(S&&((S+2*q)**2+s*t===0)&&(d!==2||q===0))throw Error("golden forced d");
  diagnostics++;
 }
}
console.log(JSON.stringify({congr,pairs,hits,diagnostics}));
for(const [m,D,h,M] of [[2699,172,-4,[22,21,-35,-23,14]],[12011,364,2,[-68,76,-39,16,14]],[6571,236,4,[57,25,-48,-20,-15]]]){
 const [a,b,c,d]=M, s=a+b,t=c+d;
 const A=M.reduce((x,y)=>x+y*y,0), C=M.reduce((x,y)=>x+y*y*y,0);
 if(C!==3*m*h-1||D!==A-m+h||M.reduce((x,y)=>x+y,0)!==-1||!s||!t||s===-t
  ||Math.max(...M.map(Math.abs))>=Math.sqrt(m/2))throw Error("positive q=1 fixture");
}

```
