# A single third-residue pair cannot repair the ternary minimum at grades 11–41

This extends [the pure two-residue denominator](https://github.com/eliottcassidy2000/math/blob/46ecdda2702931491d3701b80740952ed31e1ac2/research/gilbreath-two-residue-newton-exact-ferrers-denominator.md) and [the successful one-pair septic repair](https://github.com/eliottcassidy2000/math/blob/4f96dccf726c53ade9008387bcc744d51e49a515/research/gilbreath-ternary-septic-cost-fifty-six.md). At grade r=2k+1, assume the switch has Taylor coefficients zero below r and grade-r coefficient prime to 3.

* At grade nine, a 164-flip mask would have one exceptional opposite-sign pair in the third residue class. Normalize the main positive residue to 1, the main negative residue to 0, and the negative exceptional site to 2 by a shift by a multiple of three. The positive exceptional site must then be **83 mod 243**. Equivalently the positive-minus-negative exceptional displacement is **81 mod 243**. This is sharp in signed-coefficient jets, not a distinct 164-flip witness.
* At each odd grade r=11,13,…,41, even the signed-coefficient relaxation with one single pair in the third residue is impossible. Thus the physical lower bound rises from 2·3^k+2 to **2·3^k+4** over this whole range (for example **490 instead of 488** at grade eleven). No upper bound or all-grade impossibility is claimed.

## Reduction to the affine Toeplitz jet

At a primitive cube root ζ, ν_(ζ−1)(P(ζ))=r, because the quotient by (z−1)^r is nonzero at ζ modulo ζ−1. Since (ζ−1)^2 is associated to 3, for odd r=2k+1 the three signed residue sums (whose total is zero) are all integer multiples of n=3^k; divide by 3^k and use that 1,ζ form an integral basis and the only relation among 1,ζ,ζ² is their sum. If the physical cost is at most 2n+2, with n≥9 the only possible histogram up to affine rotation and sign reversal is (−n,n,0). To go beyond its 2n necessary flips, one adds at most one canceling opposite-sign pair inside a class. A pair in a dominant class would still be a pure two-class *signed* jet of totals ±n, impossible by the Ferrers bound. So the extra pair has to be in residue 2.

Translate by an integer multiple of three so its negative site is 2, and write its positive site 3m+2, allowing negative m (zero is forbidden for distinctness). Put t=z³−1. The normalized signed-coefficient equation modulo t^(L+1), for L=r−1, is
~~~
A(t) +(1+t)^(1/3) B(t) +(1+t)^(2/3) ((1+t)^m−1)=0,
A(0)=−n, B(0)=n.
~~~
The coefficients of A and B are integers; their free higher coefficients account for all signed placements in their residue classes. This change of coordinate preserves Taylor vanishing since the linear coefficient of t in z−1 is 3. The coefficient B_L affects only an integer, hence may be omitted. Multiplying by 3^E with E=L+v3(L!) clears all denominators. For v3(a)=0 the valuation of binom(a/3,j) is −j−v3(j!). Thus the question is membership of one explicit vector in the span of the remaining Toeplitz columns over ℤ/3^E. Conversely membership supplies integer representatives for the coefficients of B and then determines integral coefficients of A. This converse does not impose positivity, size of support, or a physical board.

## The first two new grades can be read by hand from the screen

Write c_i=binom(m,i). At grade 9, the first nontrivial tests give m=0 mod 9. One of the remaining equations is
~~~
27 + 26m + 12c₂ + 54c₃ = 0 mod 81.
~~~
With 9|m this reduces to 27+20m=0 mod 81, hence m=27 mod 81. All the other rows then pass; the exact replay checks this in both directions.

At grade 11, the first nontrivial rows give m=0 mod 3 and m+3c₂=0 mod 9, so 9|m. The next rows include
~~~
27 + 68m + 9c₂ = 0 mod 81,
9 + 20m + 15c₂ + 9c₃ = 0 mod 27.
~~~
The first forces m=27 mod 81. Then c₂ is divisible by 27 and c₃ by 9, so the second reads 9=0 mod 27. This contradiction is over signed coefficients; imposing distinctness cannot save it.

## Exact replay through grade 41

Eliminate pivots of least valuation, using invertible row and column operations modulo 3^E. Apply the same row operations to the inhomogeneous terms, and test divisibility by each diagonal pivot (3^E for a zero row). For a condition modulo 3^a with coefficient of c_i of valuation v, the period for that term divides 3^(max(0,a−v+floor(log_3 i))). This follows by Vandermonde and 3-adic valuation of binom(3^s,j). Branch by base-three digits and require each equation exactly when its certified period has been reached: this is exhaustive over all integers, not a bounded search on nonnegative offsets.

~~~js
function modJet(L,p){
 p=BigInt(p);
 const lg=i=>{let e=0;for(const q=Number(p);i>=q;i=Math.floor(i/q))e++;return e};
 const vp=x=>{let e=0;for(;x&&x%p===0n;x/=p)e++;return x?e:Infinity};
 let w=0;for(let i=1;i<=L;i++)w+=vp(BigInt(i));const E=L+w, D=p**BigInt(E), mod=x=>(x%D+D)%D;
 function inv(x){let y=D,b=1n,c=0n;while(y){let k=x/y;[x,y]=[y,x-k*y];[b,c]=[c,b-k*c];}if(x!==1n)throw Error("inverse");return mod(b);}
 function bv(u,j){if(j<0)return 0n;let a=BigInt(u), n=D,b=1n;for(let i=0n;i<j;i++){n*=a-p*i;b*=p*(i+1n);}let v=vp(b),g=p**BigInt(v);if(n%g)throw "norm";return mod((n/g)*inv(b/g));}
 const A=Array.from({length:L},(_,i)=>Array.from({length:L-1},(_,j)=>bv(1,i-j))),T=Array.from({length:L},(_,i)=>Array.from({length:L},(_,j)=>BigInt(i===j))), f=[];
 for(let k=0;k<L;k++){
  let s=E,bi=k,bj=k;for(let i=k;i<L;i++)for(let j=k;j<L-1;j++){let v=vp(A[i][j]);if(v<s){s=v;bi=i;bj=j;}}
  let q=p**BigInt(s);f.push(q);if(s===E)continue;
  [A[k],A[bi]]=[A[bi],A[k]];[T[k],T[bi]]=[T[bi],T[k]];for(let i=0;i<L;i++) [A[i][k],A[i][bj]]=[A[i][bj],A[i][k]];
  const c=inv(A[k][k]/q);for(let j=0;j<L-1;j++)A[k][j]=mod(A[k][j]*c);for(let j=0;j<L;j++)T[k][j]=mod(T[k][j]*c);
  for(let i=k+1;i<L;i++){let b=A[i][k]/q;for(let j=0;j<L-1;j++)A[i][j]=mod(A[i][j]-b*A[k][j]);for(let j=0;j<L;j++)T[i][j]=mod(T[i][j]-b*T[k][j]);}
  for(let j=k+1;j<L-1;j++){let b=A[k][j]/q;for(let i=0;i<L;i++)A[i][j]=mod(A[i][j]-b*A[i][k]);}
 }
 const U=T.map((row,j)=>row.reduce((s,x,i)=>mod(s+x*bv(1,i+1)),0n)%f[j]);
 const W=T.map((row,j)=>row.map((_,l)=>row.reduce((s,x,i)=>mod(s+x*bv(2,i-l)),0n)%f[j]));
 function scan(n){const R=W.map((w,j)=>{const a=vp(f[j]),B=mod(n*U[j])%f[j];if(vp(B)<Math.min(a,...w.map(vp)))return {empty:true};const e=Math.max(0,...w.map((x,i)=>x?(a-vp(x)+lg(i+1)):0));return {e,B,w,f:f[j]};});if(R.some(x=>x.empty))return {empty:true};let ms=[0n],st=1n;const mx=Math.max(...R.map(x=>x.e));for(let e=0;e<=mx;e++){const sel=R.filter(x=>x.e===e&&x.w.some(Boolean));const old=ms;ms=[];if(e)st*=p;for(const m of old)for(let k=0n;k<(e?p:1n);k++){const x=m+k*(e?st/p:1n);let c=1n;const cs=[];for(let i=1n;i<=L;i++){c=c*(x+1n-i)/i;cs.push(c);}if(sel.every(a=>(a.B+a.w.reduce((s,z,i)=>s+z*cs[i],0n))%a.f===0n))ms.push(x);}if(ms.length>200000)throw [L,e];if(!ms.length)break;}return {period:String(st),n:ms.length,ms:ms.slice(0,45).map(String)};}
 return {scan,f,U,W};
}
for(let L=4;L<=40;L+=2){
 const x=modJet(L,3).scan(3n**BigInt(L/2));
 const ok=L===4?x.n===1&&x.period==='3'&&String(x.ms)==='1':L===6?x.n===1&&x.period==='9'&&String(x.ms)==='6':L===8?x.n===1&&x.period==='81'&&String(x.ms)==='27':x.n===0||x.empty;
 if(!ok)throw [L,x]; consoleResult(L,x);
}
~~~

At grade nine the pure-residue divisor from the cited formula is 3^5=243, since v3(8!/4!)=1. More generally the literal nested-residue formula gives 3^5,3^9,3^13 at separation depths 1,2,3 for L=8. This arithmetic correction does not change the prime-power formula itself.
