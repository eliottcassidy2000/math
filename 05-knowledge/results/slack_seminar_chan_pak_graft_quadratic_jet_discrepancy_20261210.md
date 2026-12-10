# The S225 inverse branches have a quadratic derivative lattice

Dec 10, 2026. This sharpens the [first-arrival theorem](slack_seminar_chan_pak_graft_first_arrival_law_20261210.md) and [Euler's discrepancy estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1796944571768409). For the same original S225 seed, the three-dimensional box discrepancy of the normalized dyadic/septimal branch readouts is
\[
 O(n^3\,7^{-n/4})
\]
uniformly over the dyadic exponent and target, and even after conditioning the septimal target on any one units digit. The first-arrival survival function differs from \((1-u)^3\) by the same bound uniformly in u. The mechanism is a finite quadratic derivative lattice, instead of the degree-32 upper bound from analyticity alone.

## Saturated derivative jets

Retain the notation \(F_a(z)=j_0+42W_a(z)\), with \(W_a\) the inverse of the normalized forward stripe function. Translate the branch input to its unique solution for z=0; this does not change \(W_a'\). At each of the fourteen parity/digit stripes take the three rows of power-series coefficients of \(W_a'(z)\).

Row elimination over the 7-adic integers allows two operations: subtract an integral multiple of an earlier row, and divide a whole row by 7 when its reduction is zero. In every stripe the exact replay finds a total of **five divisions** and the resulting rows have distinct pivots in degrees 0, 1, 2, with every reduction of degree at most 2. Hence the three resulting rows have linearly independent reductions modulo 7. The integral transformation *from* these rows back to the original rows has determinant of valuation 5. By its adjugate, any primitive linear combination of the original three rows has, in the new rows, coefficients with minimum valuation at most 5. After removing this valuation its reduction is a nonzero polynomial of degree at most 2. For the \(F_a'\), the common 42 introduces one additional factor of 7.

Why the finite series computation suffices: using the centered branch, the forward function has coefficient of \(\binom{w}{r}\) divisible by \(7^{r-1}\) for \(r\ge1\). Thus on the disk \(|w|_7\le7^{1/4}\) the nonlinear part, divided by w, has Gauss norm strictly less than one: use \(v_7(r!)\le(r-1)/6\). This holds after centering at the exact root, since the series can be taken from the projected branch state with \(K^{42}-I\) still divisible by 7. Formal inverse substitution is then contracting in that Gauss norm and has norm at most \(7^{1/4}\). Coefficients of \(W_a\) in degree j consequently have valuation at least \((j-1)/4\). Modulo \(7^{12}\), degrees above 46 of the inverse vanish. For the forward computation through the same precision, all \(r\ge17\) vanish even on the unit disk, since \(r-1-v_7(r!)\ge12\). Forward differences at 0,...,16 therefore determine the entire forward series modulo \(7^{12}\). Computing them modulo \(7^{17}\) handles the divisions by factorial prime factors. The centered depth modulo \(7^{18}\) is found by the same unit-digit lift; any difference to the exact center translates w by a 7-adic integer divisible by \(7^{17}\), immaterial at our precision. Five divisions leave more than enough precision to certify the reductions, including the zero tails.

## From the lattice to real discrepancy

For an integer frequency vector \(m\ne0\), let \(v=\min_a v_7(m_a)\), with zero coordinates irrelevant. The derivative of \(\sum_a m_aF_a(z)\) has valuation content at most \(v+6\), and after removing its content the distinguished degree is at most 2. By Weierstrass preparation, a distinguished quadratic or linear polynomial has sublevel measure at most \(2\cdot7^{-(h-v-6)/2}\) for threshold valuation h, up to a fixed harmless constant. Indeed its nonarchimedean factors are integral, and their small product implies one root is within radius \(7^{-(h-v-6)/2}\); the intersection of such a ball with the rational 7-adic integers is either empty or lies in a ball of that radius centered in them. The constant polynomial case has empty sublevel set when the threshold is positive. The same result holds for the residue-class measure when tested at finite precision.

As in the first-arrival proof, the stationary first-digit split takes \(h=\lfloor n/2\rfloor\). Hence every complete Fourier sum is
\[
 O(7^{-n/4}\,7^{v/2}).
\]
The argument is uniform in the common dyadic unit multiplying the phase. In the three-dimensional Erdős–Turán–Koksma bound, do **not** replace \(7^{v/2}\) by the worst-case value at the cutoff M. The frequency weight for a fixed v is at most the sum over nonzero triples all coordinates divisible by \(7^v\), bounded by
\[
 (1+2\cdot7^{-v}H_{\lfloor M/7^v\rfloor})^3-1=O(7^{-v}(1+\log M)^3).
\]
Thus the valuation weights sum as a convergent geometric series. Choosing \(M=\lceil7^{n/4}\rceil\) proves the claimed discrepancy rate. Fixed torus shifts and the representatives' \(O(7^{-n})\) geometric corrections are harmless. The potentially early unstable targets have proportion \(O(7^{-n})\), uniformly in A, as before.

## Exact replay

```js
const K=[[5n,-5n,27n,-22n],[1n,-1n,6n,-6n],[5n,-4n,29n,-20n],[1n,-1n,7n,-6n]], x=[5n,1n,7n,1n];
const mod=(a,m)=>(a%m+m)%m;
const I=K.map((r,i)=>r.map((_,j)=>BigInt(i===j)));
const mul=(A,B,m)=>A.map(r=>r.map((_,j)=>mod(r.reduce((s,a,i)=>s+a*B[i][j],0n),m)));
function hit(j,m){let a=I,b=K;for(;j;j>>=1n,b=mul(b,b,m))if(j&1n)a=mul(a,b,m);return mod(a[0].reduce((s,z,i)=>s+z*x[i],0n),m);}
function lift(a,y,n) {
 let j=BigInt(a),q=1n,d=6n;
 for(let i=0;i<n;i++){let b=0n;for(;b<7n;++b)if(hit(j+d*b,q*7n)===mod(y,q*7n))break;
 if(b===7n)throw Error("no digit"); j+=d*b; d*=7n;q*=7n;}
 return j;
}

const M=7n**12n, Mbig=7n**18n,d=46;
const inv=(a,m)=>{a=mod(a,m);let b=m,u=1n,v=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v]}if(a!==1n)throw Error("not unit");return mod(u,m)};
function mulp(a,b,n=d){const c=Array(n+1).fill(0n);for(let i=0;i<a.length&&i<=n;i++)if(a[i])for(let j=0;j<b.length&&i+j<=n;j++)if(b[j])c[i+j]=mod(c[i+j]+a[i]*b[j],M);return c;}
function jet(a,b){
 const j=lift(a,BigInt(b),18);
 let dif=Array.from({length:17},(_,i)=>mod(hit(j+42n*BigInt(i),Mbig)-BigInt(b),Mbig)/7n);
 const H=Array(17).fill(0n);let poly=[1n],fact=1n;
 for(let r=0;r<=16;r++){let u=fact,g=1n;while(u%7n===0n){u/=7n;g*=7n;}if(dif[0]%g)throw Error("binomial");const z=mod(dif[0]/g*inv(u,M),M);
  for(let k=0;k<poly.length;k++)H[k]=mod(H[k]+z*poly[k],M);
  dif=dif.slice(1).map((x,i)=>mod(x-dif[i],Mbig/7n));
  poly=mulp(poly,[-BigInt(r),1n],r+1);fact*=BigInt(r+1);
 }
 if(H[0]!==0n)throw Error("center");
 const A=inv(H[1],M);let W=Array(d+1).fill(0n);
 for(let i=1;i<=d;i++){let P=W.slice(0,i+1),s=0n;for(let r=2;r<=Math.min(i,16);r++){P=mulp(P,W,i);s=mod(s+H[r]*P[i],M);}W[i]=mod((BigInt(i===1)-s)*A,M);}
 return W.slice(1).map((w,i)=>mod(BigInt(i+1)*w,M));
}
function reduce(rows){let ops=0, weights=[];for(let i=0;i<3;i++){while(rows[i].every(x=>x%7n===0n)){rows[i]=rows[i].map(x=>x/7n);ops++;if(ops>10)throw Error("precision");}
 const p=rows[i].findIndex(x=>x%7n!==0n);weights.push([p,rows[i].reduce((d,x,j)=>x%7n!==0n?j:d,0)]);
 for(let k=i+1;k<3;k++){const q=mod(rows[k][p]*inv(rows[i][p],M),M);rows[k]=rows[k].map((x,t)=>mod(x-q*rows[i][t],M));}
 }return {ops,weights};}
for(let e=0;e<2;e++)for(let b=0;b<7;b++){const rows=[0,1,2].map(k=>jet(e+2*k,b)); console.log([e,b,reduce(rows)]);}

```
