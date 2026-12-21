# Cancel an entire common radial block in the retirement spectral comparison

[Gauss's block reduction](https://github.com/eliottcassidy2000/math/blob/e9d412065946f3b83b15e395b1fc97f9f6008be6/research/gauss-erdos600-retirement-full-laplacian-blocks.md) compares the union core in active dimension j, padded by one K₂, to the XOR core in active dimension j+1. The unresolved common-symmetry comparison starts with 4j+2 eigenvalues on each side. There is an exact shared factor of degree j+1 in this residual problem: the unshifted origin-even radial spectrum of union(j) is identical to the punctured-cube radial spectrum of the even XOR(j+1) shore. The remaining comparison therefore has at most **3j+1 eigenvalues per side**. Exact integer Sturm verification proves the full sorted union-over-XOR comparison for **1≤j≤24**. No assertion of unshifted dominance for all j follows; compare [Euler's all-dimensions shifted interlacing](https://github.com/eliottcassidy2000/math/blob/6aab97cc0fbf24322ffbcb1082e393aafa11ca49/research/euler-erdos600-subdouble-laplacian-rank-two-interlacing.md).

## The common polynomial

For the full cube in dimension j let C_j(x)=Π_(k=0)^j(x−2k) be its radial Laplacian characteristic polynomial. Let R_j be its first principal minor (delete level zero without changing degrees), and S_j its first two-level minor. The normalized origin masses in the radial eigenbasis are w_k=2^(−j) binom(j,k), by grouping the Walsh characters by their subset size. Thus
```
R_j/C_j = Σ_k w_k/(x−2k),
C_j = (x−j)R_j − j S_j.
```
In the even union sector the restored origin has diagonal 2j and its normalized coupling squared is 2j. The rest of the radial block is unchanged from the corresponding full cube principal minor. Its characteristic polynomial is (x−2j)R_j−2jS_j=2C_j−xR_j.

For even XOR at dimension j+1 the punctured cube deletes level zero and lowers the singleton diagonal by one. Its radial characteristic polynomial is R_(j+1)+S_(j+1)=(x R_(j+1)−C_(j+1))/(j+1). The Green function formula and the binomial identity k binom(j+1,k)/(j+1)=binom(j,k−1) reduce this to x R_j(x−2). Finally
```
x R_j(x)/C_j(x)      = 1 + Σ_k 2k w_k/(x−2k),
x R_j(x−2)/C_j(x)    = 1 − Σ_k 2(j−k) w_k/(x−2k−2).
```
The two sums agree after shifting k, by binomial adjacent weights. Therefore x R_j(x−2)=2C_j−xR_j, identifying the shared block without numerical comparison. Both spectra thus contain zero and the same j positive radial eigenvalues in those sectors.

## Exact finite certificate

To compare the remaining eigenvalues, construct integer polynomials for the two shared-radial multisets. On the union side take the j-dimensional even and odd r=0 blocks and their shifts by 2. On the XOR side use the (j+1)-dimensional r=0 even/odd blocks together with one r=1 block of each sign. The latter appear once in the shared S_j-invariant sector: in the standard representation of S_(j+1), the S_j-invariant subspace has dimension one (constant on the first j coordinates and with total sum zero). No r≥2 has an invariant vector there; alternatively these four blocks already have exactly the full dimension 4j+2, and the r=0 pieces and the exhibited two r=1 pieces are orthogonal.

The replay cancels their full monic GCD, then uses positively scaled Euclidean Sturm sequences and only rational endpoint evaluations. Repeated roots are counted by removing one squarefree layer at a time. In any rational test interval containing roots of just one side, the difference of cumulative counts is monotone, so testing endpoints suffices. Otherwise split until disjoint; midpoint roots are avoided explicitly. The grid method certifies intervals, not just sampled signs. The verified invariant is N_XOR(x)−N_union(x)≥0, equivalent to sorted union-over-XOR. At j=24 the common degree is 25 and the exact test uses 659 intervals, reaching depth 29.

```js

function cut(p){while(p.length&&p.at(-1)===0n)p.pop();return p;}
const bgcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a};
function prim(p){let g=p.reduce(bgcd,0n);return g?p.map(x=>x/g):p;}
function sub(a,b,j=0,c=1n){const z=a.slice();while(z.length<b.length+j)z.push(0n);for(let i=0;i<b.length;i++)z[i+j]-=c*b[i];return cut(z);}
function rem(a,b){let r=a;const c=b.at(-1),k=c<0n?-c:c;while(r.length>=b.length){const v=r.at(-1)*(c<0n?-1n:1n);r=prim(sub(r.map(x=>x*k),b,r.length-b.length,v));}return r;}
function gcd(a,b){while(b.length)[a,b]=[b,rem(a,b)];return a.at(-1)<0n?a.map(x=>-x):a;}
function div(a,b){const q=Array(a.length-b.length+1).fill(0n);let r=a;
 while(r.length>=b.length){const j=r.length-b.length,c=r.at(-1)/b.at(-1);if(c*b.at(-1)!==r.at(-1))throw Error("inexact");q[j]=c;r=sub(r,b,j,c);}
 if(r.length)throw Error("residual");return q;}
function mul(a,b){const q=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)q[i+j]+=a[i]*b[j];return q;}
function jac(a,U,r,e,shift=0){let A=[],P=[1n];const start=r||(U&&!e?0:1);
 for(let j=start;j<=a-r;j++){const dia=BigInt((j===0?2*a:j===1?a+(U?2*e:2*e-1):a)+shift);
  let T=mul(P,[-dia,1n]);if(j>start){const k=j-1;let beta=(k+1-r)*(a-k-r)*(k===0?2:1);T=sub(T,A,0,BigInt(beta));}
  [A,P]=[P,T];
 }return P;
}
const deriv=p=>p.slice(1).map((x,i)=>x*BigInt(i+1));
function sturm(s){if(s.length<=1)return [];const r=[s,prim(deriv(s))];while(r.at(-1).length>1){const b=rem(r.at(-2),r.at(-1));if(!b.length)break;r.push(b.map(x=>-x));}return r;}
function allSturm(s){let L=[];while(s.length>1){let g=gcd(s,deriv(s));L.push(sturm(div(s,g)));s=g;}return L;}
function val(p,x,y){let t=p.at(-1),den=1n;for(let j=p.length-2;j>=0;j--){den*=y;t=t*x+den*p[j];}return t;}
function variations(L,x,y){let count=0;for(const S of L){let last=0;for(const p of S){const v=val(p,x,y),s=v<0n?-1:v>0n?1:0;if(s!==0){if(last!==0&&last!==s)count++;last=s;}}}return count;}
function test(j){
 const u=[jac(j,true,0,0),jac(j,true,0,0,2),jac(j,true,0,1),jac(j,true,0,1,2)].reduce(mul);
 const v=[jac(j+1,false,0,0),jac(j+1,false,0,1),jac(j+1,false,1,0),jac(j+1,false,1,1)].reduce(mul);
 if(u.length!==4*j+3||v.length!==u.length)throw Error("dimension");
 const g=gcd(u,v),p=div(u,g),q=div(v,g),P=allSturm(p),Q=allSturm(q);
 let nodes=0,deep=0,min=0;
 // Rational endpoints have a common dyadic denominator for every call.
 function walk(l,r,den,lp,lq,rp,rq,depth){
  nodes++;deep=Math.max(deep,depth);
  // roots up to endpoints; signs reversed because variations decline left to right
  const A=lp-rp,B=lq-rq;
  const du=(v0q-lq)-(v0p-lp),dv=(v0q-rq)-(v0p-rp);
  min=Math.min(min,du,dv);
  if(!A||!B)return;
  if(depth>360)throw Error("separation");
  let m=l+r, next=den*2n, l2=l*2n,r2=r*2n;
  while(val(p,m,next)===0n||val(q,m,next)===0n){m=l2+m;l2*=2n;r2*=2n;next*=2n;}
  const mp=variations(P,m,next),mq=variations(Q,m,next);
  walk(l2,m,next,lp,lq,mp,mq,depth+1);
  walk(m,r2,next,mp,mq,rp,rq,depth+1);
 }
 const l=-1n,r=BigInt(2*j+12),den=1n, v0p=variations(P,l,den),v0q=variations(Q,l,den);
 const rp=variations(P,r,den),rq=variations(Q,r,den);
 if(v0p-rp!==p.length-1||v0q-rq!==q.length-1)throw Error("range");
 walk(l,r,den,v0p,v0q,rp,rq,0);
 return [j,g.length-1,nodes,deep,min];
}

const result=Array.from({length:24},(_,i)=>test(i+1));
if(result.some(([j,g,n,d,m])=>g<j+1||m<0))throw Error("ordering");
console.log(result);
```

This shrinks the difficult spectral sector in the finite retirement host, not the original extremal problem #600.
