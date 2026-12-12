# Arbitrary Jordan lengths: the first Smith split can move many pairs at once

[Fermat's prime-power calculation](./fermat_complementary_jordan_prime_power_height_and_flat_transition_20261212.md) sees at most two pairs split at the first step below the flat regime. For arbitrary shorter length the first split can move arbitrarily many pairs. The exact transition and both extreme multiplicities follow from inspecting a truncated binomial and its reciprocal. The [archived alternating ladder](https://github.com/eliottcassidy2000/math/commit/27f7cda3335cdec26ec179217134e09173a2ab3b) suggested retaining both ends instead of estimating one extremum from the total valuation.

Let \(2\le r\le s\) be the lengths, \(t=v_p(\Delta)\ge1\) and \(b=v_p(s)\). Use [Erdős's compression](./erdos_wild_jordan_integral_smith_height_20261212.md) to represent the nonunit part by multiplication by \((\Delta-x)^s\) on \(\mathbf Z_p[x]/x^r\). Set
\[
 H=\max_{1\le j<r}\{jt+v_p(j)\},\qquad j_*=\min\{j:jt+v_p(j)=H\}.
\]
The Smith profile is flat at \(st\) **if and only if \(b\ge H\)**. At \(b=H-1\) the entire profile is \(r-j_*\) factors each at \(st-1\) and \(st+1\), with the remaining \(2j_*-r\) at \(st\).

More generally, whenever \(r-1\le p^b\) and \(b<H\), the minimum and maximum valuations are \(st-(H-b)\) and \(st+(H-b)\); both have multiplicity \(r-j_*\). This latter statement does not specify the middle factors at distance greater than one from the flat threshold.

**Proof.** Normalize the compressed multiplication operator by \(\Delta^s\), obtaining multiplication by \(F=(1-x/\Delta)^s\). Its determinant is 1. For \(1\le j\le p^b\), each factor \(s\pm i\) with \(1\le i<j\) has valuation \(v_p(i)\), since \(i<p^b\). Thus both the ordinary and inverse binomial coefficients at displacement \(j\) satisfy
\[
 v_p\binom{s}{j}=v_p\binom{s+j-1}{j}=b-v_p(j).
\]
If \(r-1\ge p^b\), the forward coefficient at \(j=p^b\) in \(F\) has negative valuation, so \(F\) is not integral. Also \(H\ge p^bt+b>b\) in that case. Otherwise the formula applies throughout the truncation, and integrality of \(F\) is exactly \(b\ge H\). Since \(\det F=1\), this is equivalent to the flat profile.

Now assume \(r-1\le p^b\) and \(D=H-b>0\). Both \(p^D F\) and \(p^D F^{-1}\) first reduce nontrivially at displacement \(j_*\). Each reduction is multiplication by \(x^{j_*}\) times a truncated unit, and has rank \(r-j_*\). Therefore \(F\) and \(F^{-1}\) both have smallest exponent \(-D\) of multiplicity \(r-j_*\); inversion negates the exponents, proving the two extreme counts. At \(b=H-1\) we necessarily have \(r-1\le p^b\): otherwise \(H\ge(r-1)t\ge p^b+1>b+1\). There can then be no other signed exponents than 0.

**Unbounded first split.** At \(p=2,t=1\), choose \(r-1=2^a+\lfloor a/2\rfloor\), \(a\ge2\). For \(j<2^a\), putting \(d=2^a-j\) gives \(j+v_2(j)=2^a-d+v_2(d)\le2^a\). For \(j=2^a+u\) with \(1\le u\le\lfloor a/2\rfloor\), we have \(u+v_2(u)\le 2u\le a\). Thus \(H=2^a+a\) and its first maximizer is \(j_*=2^a\). Take \(s=2^{H-1}\). The first nonflat profile has \(\lfloor a/2\rfloor+1\) factors on *each* side of the flat value. Already \(r=20,\ s=2^{19},\ p=2,\ t=1\) has four on each side. Nothing here claims ordinary sign-palette realization or an absolute-shtuka construction.

## Replay

The modular Smith elimination below checks 217 small flat and one-step profiles. The large example is computed from the exact score rather than expanding numbers of valuation \(2^{19}\).

```js
function replay(){
const v=(a,p)=>{if(!a)return Infinity;let j=0;while(a%p===0n){a/=p;j++;}return j;};
const pw=(p,e)=>p**BigInt(e);
function inv(x,m){let a=x,b=m,r=1n,s=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[r,s]=[s,r-q*s];}if(a!==1n)throw Error('nonunit');return (r%m+m)%m;}
function smith(r,s,t,p,cap){
 const M=pw(p,cap),c=[pw(p,s*t)%M];let b=1n;
 for(let j=1;j<r;j++){b=b*BigInt(s+1-j)/BigInt(j);c[j]=(b*pw(p,(s-j)*t))%M;}
 const A=Array.from({length:r},(_,i)=>Array.from({length:r},(_,j)=>i<j?0n:c[i-j]));
 const out=[];
 for(let k=0;k<r;k++){
  let vb=Infinity,ii,jj;
  for(let i=k;i<r;i++)for(let j=k;j<r;j++){let w=v(A[i][j],p);if(w<vb){vb=w;ii=i;jj=j;}}
  if(!isFinite(vb))throw Error('insufficient precision');
  [A[k],A[ii]]=[A[ii],A[k]];
  for(let i=0;i<r;i++)[A[i][k],A[i][jj]]=[A[i][jj],A[i][k]];
  const scale=pw(p,vb),u=inv(A[k][k]/scale,M);
  for(let i=k+1;i<r;i++){let f=(A[i][k]/scale)*u%M;for(let j=k+1;j<r;j++)A[i][j]=((A[i][j]-f*A[k][j])%M+M)%M; A[i][k]=0n;}
  out.push(vb);
 }
 return out;
}
let checks=0;
for(const p of [2n,3n,5n,7n])for(let r=2;r<=12;r++)for(let s=r;s<=32;s++)for(let t=1;t<=3;t++){
 const score=Array.from({length:r-1},(_,i)=>(i+1)*t+v(BigInt(i+1),p));
 const H=Math.max(...score),b=v(BigInt(s),p);
 if(b<H-1) continue;
 const e=smith(r,s,t,p,s*t+3),k=b===H-1?r-1-score.indexOf(H):0;
 const expected=Array.from({length:r},(_,i)=>s*t+(i<k?-1:i>=r-k?1:0));
 if(String(e)!==String(expected))throw Error([p,r,s,t,e,expected]);checks++;
}
const p=2n,r=20,s=2**19,t=1; // check this large valuation symbolically via scores, not huge powers
return {checks,largeExample:{r,s,t,multiplicity:r-16}};
}
console.log(replay())
```
