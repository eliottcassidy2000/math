# Seven-symbol frontier: the exact radius-one rate and a one-slice law at every radius

Continue [the sharp rates for alphabets \(2,3,5\)](sharp_nonpermutive_frontier_spectral_radius_p2_p3_p5_20261211.md). At \(p=7,R=1\), the largest nonpermutive frontier survival radius is
\[
 \frac{5+2\cos(\pi/7)}7 .
\]
More generally, at every radius \(R\) among gates having **exactly one nonpermutive farthest-input slice**, the largest rate is
\[
 1-\frac{2-2\cos(\pi/7)}{7^R}.
\]
Writing \(M=7^{R-1}\), precisely \(588M\,14^{M-1}\) such labeled gates attain it. The cases with at least two bad slices are not settled by this calculation.

Use unnormalized folded matrices on the three increment pairs \(\{\pm1\},\{\pm2\},\{\pm3\}\). There are 4,208 distinct nonpermutive matrices and 39 permutation matrices. Exact integer checks below show that all but three nonpermutive matrix types have spectral radius \(<27/4\). The three exceptions are simultaneous cyclic permutations of
\[
 A_*=\begin{pmatrix}5&1&0\\1&5&1\\0&1&6\end{pmatrix},
\]
each with multiplicity 196 among the seven-symbol slices. For example \(g=(0,5,4,3,2,1,0)\) gives the displayed matrix. Its spectral radius is \(5+2\cos(\pi/7)>34/5\), by the characteristic polynomial \(t^3-t^2-2t+1\) of \(A_*-5I\).

Now add any permutation slices. Each has row and column sums 7, so its symmetric part minus \(7I\) is negative semidefinite. For a real nonnegative Perron vector, the quadratic form sees only the symmetric part. If \((A+A^\top)/2< (34/5)I\), adding any of the centered permutation matrices preserves that upper bound. There are precisely 69 other bad matrices to check. For each of them and **each** nonidentity permutation count matrix \(P\), the integer replay proves \((A+A^\top+P+P^\top)/2<(7+34/5)I\), again making the shifted eigenvalue too small. Further centered permutation matrices can only lower this bound. Therefore at an optimum the one bad slice is an \(A_*\) type and every other matrix is \(7I\). The latter count is exactly 14, as the slice preserves the unit-distance seven-cycle, whose automorphisms are dihedral.

The integer checks for a nonsymmetric bad matrix at radius one use principal minors of \(27I-4A\). Positive principal minors make its inverse entrywise nonnegative (direct adjugate formula in dimension three), so its positive inverse applied to \(\bf1\) proves \(\rho(A)<27/4\). The symmetric inequalities use Sylvester's criterion.

```javascript

function word(w){let g=[0];for(let i=1;i<7;i++){g.push(w%7);w=Math.floor(w/7);}return g;}
function mat(g){let m=Array(9).fill(0);for(let a=1;a<=3;a++)for(let x=0;x<7;x++){let d=(g[(x+a)%7]-g[x]+7)%7;if(d)m[3*(a-1)+Math.min(d,7-d)-1]++;}return m;}
const bad=new Map,good=new Map;
for(let w=0;w<7**6;w++){let g=word(w),m=mat(g).join(","),D=new Set(g).size===7?good:bad;D.set(m,(D.get(m)||0)+7);}
if(bad.size!==4208||good.size!==39||good.get("7,0,0,0,7,0,0,0,7")!==14)throw Error("census");
const read=x=>x.split(",").map(Number);
const det=([a,b,c,d,e,f,g,h,i])=>a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g);
const pd=([a,b,c,d,e,f,g,h,i])=>a>0&&a*e>b*d&&det([a,b,c,d,e,f,g,h,i])>0;
const pm=([a,b,c,d,e,f,g,h,i])=>a>0&&e>0&&i>0&&a*e>b*d&&a*i>c*g&&e*i>f*h&&det([a,b,c,d,e,f,g,h,i])>0;
const sym=(A,B,k)=>A.map((a,i)=>{let t=3*(i%3)+Math.floor(i/3);return (i%4===0?k:0)-5*(a+A[t]+B[i]+B[t]);});
let exceptional=[],check=0;
for(const [a,n] of bad){
 let A=read(a);
 if(!pm(A.map((v,i)=>(i%4===0?27:0)-4*v)))exceptional.push([a,n]);
 if(pd(sym(A,Array(9).fill(0),68)))continue;
 check++;for(const p of good.keys())if(p!=="7,0,0,0,7,0,0,0,7"&&!pd(sym(A,read(p),138)))throw Error("mix");
}
if(check!==69||exceptional.length!==3||exceptional.some(([a,n])=>n!==196||!["5,1,0,1,5,1,0,1,6","6,0,1,0,5,1,1,1,5","5,1,1,1,6,0,1,0,5"].includes(a)))throw Error("extrema");
console.log(exceptional,check);
```
