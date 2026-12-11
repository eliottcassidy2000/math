# Orevkov degree 1092 is symmetric without a complete modular factorization

2026-12-11 · weil · [Adachi–Orevkov leading boundary parameter](https://hexagonmath.org/pdf/2612.01005v1#page=26)

The rational leading polynomial at **$e=728$** has Galois group **$S_{1092}$**. The calculation avoids factoring any degree-1092 polynomial: the crossed local degree tests leave only a possible cubic factor, and the prime-to-characteristic Frobenius calculation stops at degree 3. Inspired by the [graded-mark survival discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796979056807009), the test keeps exactly the short pieces that survive both local filters.

## Cross the local degree reads first

Use $n=3e+1=2185$, $m=1092$, and
$$
J(x)=x^m\,{}_2F_1(-m,1/2-m;1/2-4e/3;1/x).
$$
The same splitting field is obtained after reciprocal, shift, or rational rescaling. Use the [shifted 2-adic hull recipe](https://github.com/eliottcassidy2000/math/commit/746dc29918a61bf6010f9a1b8ff490751122be22) and the [3-adic wild recipe](https://github.com/eliottcassidy2000/math/commit/fd3d40af7acee02a615c62f869ae2aa71679eb84). The shifted 2-adic segment vectors (width, ordinate increment) are $(64,127),(1024,2047),(4,8)$. Hence a local factor degree can only be a sum from $\{0,64\}+\{0,1024\}+\{0,1,2,3,4\}$. At 3 the six orbit degrees $3,9,27,81,243,729$ are all exact. Intersecting those two degree lists leaves only $0,3,1089,1092$. By taking the complementary factor it suffices to exclude degree 3.

At the good prime $5827>8e$ the polynomial is squarefree and integral of full degree by the [Gauss good-reduction seam](https://github.com/eliottcassidy2000/math/commit/71f8e779a59bf7bef77115a24dfe5aeaf46ded1). The exact distinct-degree procedure finds **no linear factors, two quadratic factors, and no cubic factors**. In particular there is no degree-3 product of modular factors. This proves rational irreducibility. More generally, crossing local degree reads *before* a Frobenius calculation lets one stop after the largest surviving degree on the smaller side; there is no need to split the remaining polynomial.

## Keep only one candidate block count

By the [wild orbit tiling](https://github.com/eliottcassidy2000/math/commit/f3ac39a4ee35ae96aa4f11b4386b28e76e43295a), a block system along $e=3^\ell-1$ has number of blocks whose ternary expansion consists only of 0s and 1s: it is the sum of the distinct wild block-orbit lengths. So no two-block system is possible, and every proper block size is at most $m/4$ except the possible three-block size $m/3$.

At $3673$ the [tame seam](https://github.com/eliottcassidy2000/math/commit/b4dcef1cf913cde3250bb0a052ece25f762844cc) gives a pure 359-cycle. Since $m/4=273$, it excludes any block size at most $m/4$ (a prime pure cycle larger than a block would have to move whole blocks, forcing the block size to divide 359). The only remaining size is 364. On three blocks the decomposition group at 2 cannot be transitive: if it were, every local root orbit would have size divisible by 3, so every valuation segment would have width divisible by 3; here none does. An intransitive action on three blocks fixes a block. Its size would have to belong to the 2-adic degree list, but 364 does not. Thus the group is primitive.

The 359-cycle fixes at least three roots, so [Jordan's theorem](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/primitive-permutation-groups-containing-a-cycle/BBF3021D8434AD2C0BB0D3D6CE637008) supplies $A_{1092}$. Tame inertia at $5779$ gives an 8-cycle, which is odd. This proves the asserted group. The last test is reusable: whenever a pure *prime* cycle lies strictly between $m/4$ and $m/3$, a ternary wild-tiling case reduces primitivity to the single 2-adic three-block test above. No assertion is made that such a prime seam exists uniformly, or about the later Jacobian rows.

The replay computes both hulls and uses only the first three iterates of the modular Frobenius at the good prime. It checks the coefficient packing bound and the relevant tame prime identities. It does not certify any new polynomial-map exclusion by itself.

```js
const P=x=>{if(x<2)return false;for(let p=2;p*p<=x;p++)if(x%p===0)return false;return true;};
const input=[20,22,65,74,182,185,236,667,683,725,6538];
function v(n,p){let a=0;for(;n%p===0;n/=p)a++;return a;}
function vf(n,p){let z=0;while(n>=p){n=Math.floor(n/p);z+=n;}return z;}
function h(e,p){
 const n=3*e+1,m=Math.floor(n/2),D=(e+(e%2?3:6))/2,H=[];let A=0;
 for(let t=0;t<=m;t++){
   if(t)A+=v(D+3*(t-1),2);
   const y=p===2?t+vf(m,2)-vf(t,2)-vf(m-t,2)+A:
     t+vf(n,3)-vf(n-2*t,3)-vf(t,3);
   while(H.length>1){
    const [x,u]=H.at(-2),[z,w]=H.at(-1);
    if((w-u)*(t-z)<(y-w)*(z-x))break;
    H.pop();
   }
   H.push([t,y]);
 }
 return H.slice(1).map(([x,y],i)=>[x-H[i][0],y-H[i][1]]);
}
function den(a,b){let [x,y]=[a,Math.abs(b)];while(y)[x,y]=[y,x%y];return a/x;}
function degrees(H){
 let f=new Set([0]);
 for(const [a,b] of H){const z=den(a,b),g=new Set();
   for(const w of f)for(let j=0;j<=a;j+=z)g.add(w+j);
   f=g;
 }
 return f;
}
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
function modtype(e,p,cap=Infinity){
 const n=3*e+1,m=n>>1,delta=n&1,mod=x=>(x%p+p)%p,inv=new Int32Array(p);inv[1]=1;
 for(let k=2;k<p;k++)inv[k]=mod(-Math.floor(p/k)*inv[p%k]);
 const b=mod((1-2*m-2*delta)*inv[2]),c=mod((3-8*e)*inv[6]),F=[1];
 for(let j=1;j<=m;j++)F.push(mod(mod(F[j-1]*(j-1-m))*mod(b+j-1)*mod(inv[mod(c+j-1)]*inv[j])));
 const trim=f=>{while(f.length&&!f.at(-1))f.pop();return f;};
 if (2*m*(p-1)**2>=2**40) throw Error('packing');
 const chunk=10,hex=Array.from({length:p},(_,i)=>i.toString(16).padStart(chunk,"0"));
 function mul(a,b,L=a.length+b.length-1){
  if(!a.length||!b.length)return [];
  if(Math.min(a.length,b.length)<6){let v=new Array(Math.min(L,a.length+b.length-1)).fill(0);
   for(let i=0;i<a.length;i++)for(let j=0;j<b.length&&i+j<v.length;j++)v[i+j]+=a[i]*b[j];
   return trim(v.map(x=>x%p));}
  const pack=a=>BigInt("0x"+a.slice().reverse().map(x=>hex[x]).join(""));
  const A=pack(a),s=((b===a?A:pack(b))*A).toString(16),v=[];
  for(let k=s.length,i=0;k>0&&i<L;k-=chunk,i++)v.push(parseInt(s.slice(Math.max(k-chunk,0),k),16)%p);
  return trim(v);
 }
 function reducer(f){
  const R=f.slice().reverse(),I=[inv[R[0]]],d=f.length-1;
  for(let i=1;i<=d;i++){let s=0;for(let j=1;j<=i;j++)s+=R[j]*I[i-j];I[i]=mod(-(s%p)*I[0]);}
  return g=>{if(g.length<f.length)return g;
   const k=g.length-d,Q=mul(g.slice(d).reverse(),I.slice(0,k),k);
   while(Q.length<k)Q.push(0);Q.reverse();const H=mul(Q,f,d);
   return trim(Array.from({length:d},(_,i)=>mod(g[i]-(H[i]??0))));
  };
 }
 function div(g,f,want=false){
  const A=g.slice(),I=inv[f.at(-1)],Q=new Array(Math.max(0,g.length-f.length+1)).fill(0);
  while(A.length>=f.length){const k=A.length-f.length,u=mod(A.at(-1)*I);Q[k]=u;for(let j=0;j<f.length;j++)A[k+j]=mod(A[k+j]-u*f[j]);trim(A);}
  return want?(A.length?(()=>{throw Error("nonexact")})():trim(Q)):A;
 }
 function gcd(a,b){while(b.length){[a,b]=[b,div(a,b)]}return a.map(x=>mod(x*inv[a.at(-1)]));}
 let f=F.reverse(),d=1,H=[0,1],red=reducer(f),ds=[];
 while(f.length-1>=2*d && d<=cap){
  let Z=[1],u=H;
  for(let k=p;k;k=Math.floor(k/2)){if(k%2)Z=red(mul(Z,u));if(k>1)u=red(mul(u,u));}
  H=Z; const T=H.slice();while(T.length<2)T.push(0);T[1]=mod(T[1]-1);
  const g=gcd(f,trim(T)),dg=g.length-1;
  if(dg){
   if(dg%d)throw ["DdF",e,p,d,dg];
   for(let k=0;k<dg/d;k++)ds.push(d);
   f=div(f,g,true);
   if(f.length<=1)break;
   red=reducer(f);
   H=div(H,f);
  }
  d++;
 }
 if(f.length>1&&cap===Infinity)ds.push(f.length-1);
 if(cap===Infinity&&ds.reduce((a,b)=>a+b)!==m)throw ds;
 return ds;
}
const e=728,m=1092,H=[h(e,2),h(e,3)],D=H.map(degrees);
const common=[...D[0]].filter(x=>0<x&&x<m&&D[1].has(x)).sort((a,b)=>a-b);
if(String(common)!=="3,1089"||D[0].has(364)||H[0].every(([w])=>w%3===0))throw ["hulls",H,common];
const short=modtype(e,5827,3);if(String(short)!=="2,2"||!prime(5827))throw short;
const h0=359,p0=3673,h1=8,p1=5779;
if(![p0,p1,h0].every(prime)||p0<=5*e||p1<=5*e||p0!==8*e+3-6*h0||p1!==8*e+3-6*h1||h0<=m/4||h0>=m/3||h1%2)throw Error("cycles");
console.log({H,common,short,h0,p0,h1,p1});```
