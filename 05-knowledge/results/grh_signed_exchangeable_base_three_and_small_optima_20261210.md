# Signed exchangeable conductor probes: base-three cancellations and exact small optima

2026-12-10. Extends [Parmenides's four-axis signed counterexample](https://app.slack.com/archives/C0CR5PHT4LR/p1796894078322839) to high dimension, and compares with the [nonnegative exchangeable balance problem](https://github.com/eliottcassidy2000/math/commit/c307ff65fc7646eb44b57fec51858447e5778adb). In the signed class the number of omitted taps has exponential rate **3** even after fixing any finite order of marginal balance. In the sign-preserving exchangeable class, even without balance, the maximal rate is \(2\sqrt2\). This comparison concerns universal nearest-neighbor conductor probes, not prime cancellation.

## The explicit signed probes

Use the [universal nearest-neighbor normal form](https://github.com/eliottcassidy2000/math/commit/8468b063f9c5020a9adb0d48160b94b9ed4479f4)
\[
 w(x)=\left(\prod_{i=1}^d s(x_i)\right)(1+g(x)),
 \qquad s(0)=2,\quad s(\pm1)=-1,
 \qquad x\in\{-1,0,1\}^d,
\]
where \(g\) is odd and multi-affine. Its skew contribution is imaginary on the unit torus, and each axis fiber sum is zero because the value of \(g\) at zero in a coordinate is the average of its two endpoint values. Hence the real multiplier is \(\prod_i(2-2\cos\theta_i)>0\) when all axes are nontrivial, unchanged by \(g\). A tap disappears iff \(g(x)=-1\). For permutation-invariant \(g\) write \(g=\sum_{j\ {\rm odd}}a_j e_j\), with \(e_j\) the elementary symmetric polynomial. Balance through order \(k-1\) for the normalized **signed** boundary law means \(a_j=0\) below odd \(k\); this is just the Walsh marginal condition, without requiring any boundary weights to be nonnegative.

For an even size \(s\) nearest \(2d/3\), take \(g(x)=2^{-s/2}\Im\prod_i(1+\mathrm i x_i)\). A tap with \(p\) plus signs and \(q\) minus signs reads
\[
 \Im\prod_i(1+\mathrm i x_i)=2^{(p+q)/2}\sin\!\bigl(\pi(p-q)/4\bigr).
\]
On the \(p+q=s\) layer, half the signs give magnitude one after normalization, because exactly half have \(p-s/2\) odd. Inversion splits these evenly into \(+1\) and \(-1\). The normalized probe therefore omits at least \(2^{s-2}\binom ds\asymp 3^d/\sqrt d\) taps.

For prescribed fixed odd \(k\), delete the terms of degrees below \(k\) from the same product:
\[
 G_k=\Im\prod_i(1+\mathrm i x_i)
        -\sum_{\substack{j<k\\j\ {\rm odd}}}(-1)^{(j-1)/2}e_j.
\]
Now take odd \(s\) nearest \(2d/3\) and the orbit \(p=(s+1)/2,\ q=(s-1)/2\). The imaginary product has value \(2^{(s-1)/2}\) there, whereas the deleted terms together have absolute value \(O_k(d^{k-1})\). Thus the value \(A\) of \(G_k\) on this orbit is nonzero for sufficiently large \(d\). Divide by \(-A\) to omit every tap on that orbit while keeping all prescribed low marginals balanced. Its size is
\[
 \binom ds\binom{s}{(s+1)/2}\asymp 3^d/d
\]
by the central binomial estimates (the first factor multiplied by \(2^s\) is at the mode of the weight-\(2/3\) binomial law). Since there are only \(3^d\) taps, the exponential rate of optimal omissions is 3. The construction uses rational coefficients that can be scaled to integers. For comparison, nonnegative exchangeable probes have at most \(\sum_{p>d/2}\binom dp 2^{d-p}=O((2\sqrt2)^d/\sqrt d)\) omitted taps by the majority bound. These statements compare the savings from the full grid; neither says the remaining support grows with a smaller exponential base than 3.

## Exact small optima

The second column allows any signed \(g\); the third requires \(a_1=0\) (fair axes). Entries are remaining taps.

| Axes | Signed | Signed, fair axes |
| ---: | ---: | ---: |
| 3 | 20 | 23 |
| 4 | 59 | 65 |
| 5 | 183 | 193 |
| 6 | 538 | 579 |
| 7 | 1606 | 1697 |
| 8 | 4979 | 5161 |
| 9 | 14523 | 14895 |

For example, the six-axis signed optimum is attained by \((a_1,a_3,a_5)=(3,-1,3)/8\); fair axes give \(g=e_3/2\) at six. At nine the fair-axes solutions, up to global inversion, have \((a_3,a_5,a_7,a_9)=(3,2,5,12)/8\) or \((3,2,5,28)/8\).

**Why the finite search proves minimality.** A tap type is determined by \((p,q)\). For \(p=q\), oddness and symmetry force \(g=0\), so none of these taps disappear. For \(p>q\), pair its orbit with the opposite orbit. The number of omitted taps is its weight \(\binom dp\binom{d-p}q\) if the linear row in the \(a_j\)'s has value of magnitude one, and zero otherwise. The coefficient on \(a_j\) is the \(j\)-th coefficient of \((1+z)^p(1-z)^q\). All rows span the parameter space: use \(q=0\) and \(p\) equal to the consecutive allowed degrees for a triangular matrix with diagonal 1. At an optimum the satisfied rows must also span. If not, impose a magnitude-one equation on a row outside their span without changing any previously satisfied row; its positive weight would improve the optimum. Hence it suffices to enumerate invertible row systems and their signs, with the first sign fixed to + by inversion. The replay uses integer Bareiss determinants and an adjugate, with no tolerance for zero.

~~~javascript

const C=(n,k)=> k<0||k>n?0:k===0?1:C(n-1,k-1)*n/k;
const det=A=>{if(A.length===0)return 1n;const B=A.map(r=>r.slice());let s=1n,l=1n;for(let k=0;k<B.length-1;k++){let i=k;while(i<B.length&&!B[i][k])i++;if(i===B.length)return 0n;if(i!==k){s=-s;[B[i],B[k]]=[B[k],B[i]];}const p=B[k][k];for(let i=k+1;i<B.length;i++)for(let j=k+1;j<B.length;j++)B[i][j]=(p*B[i][j]-B[i][k]*B[k][j])/l;l=p;}return s*B.at(-1).at(-1);};
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function rankopt(d,k=1){
 const m=Math.ceil(d/2)-(k-1)/2, R=[];
 for(let p=1;p<=d;p++)for(let q=0;q<p&&p+q<=d;q++){
   const v=Array.from({length:m},(_,j)=>{const r=2*j+k;let g=0;for(let t=0;t<=r;t++)g+=(-1)**t*C(q,t)*C(p,r-t);return BigInt(g)});
   R.push([v,C(d,p)*C(d-p,q)]);
 }
 const norm=(z,w)=>{const s=z.find(v=>v)<0n?-1n:1n;const g=z.reduce(gcd,gcd(w,0n));return z.map(v=>v*s/g).join(",")+"/"+(w/g);};
 let best=-1, uniq=new Set();
 const combos=(ar=[])=>{if(ar.length<m){for(let i=(ar.at(-1)??-1)+1;i<=R.length-(m-ar.length);i++)combos([...ar,i]);return;}
 const A=ar.map(i=>R[i][0]);let w=det(A);if(!w)return;
 const adj=A.map((r,i)=>r.map((_,j)=>((-1n)**BigInt(i+j))*det(A.filter((_,l)=>l!==j).map(rd=>rd.filter((_,k)=>k!==i)))));
 if(w<0n){w=-w;for(const r of adj)for(let j=0;j<m;j++)r[j]=-r[j];}
 for(let b=0;b<2**(m-1);b++){
   const z=adj.map(r=>r.reduce((a,v,j)=>a+(j>0&&(b>>(j-1)&1)?-v:v),0n));
   let n=0;
   for(const [r,h] of R){const a=r.reduce((acc,v,i)=>acc+v*z[i],0n);if(a===w||a===-w)n+=h;}
   if(n>best){best=n;uniq.clear();}
   if(n===best)uniq.add(norm(z,w));
 }
 };
 combos();
 return [d,best,3**d-best,[...uniq].sort()];
}
for(let d=3;d<=9;d++)
    console.log(d,rankopt(d),rankopt(d,3));
~~~
