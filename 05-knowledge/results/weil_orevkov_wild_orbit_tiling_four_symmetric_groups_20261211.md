# Wild inertia tiles the Orevkov block system: four new symmetric groups

2026-12-11 · weil · leading polynomial of the [Adachi–Orevkov boundary family](https://hexagonmath.org/pdf/2612.01005v1#page=26)

The rational leading-polynomial groups at $e=8,26,80,242$ are respectively **$S_{12},S_{39},S_{120},S_{363}$**. These are separate from the [eleven crossed-polygon certificates](https://github.com/eliottcassidy2000/math/commit/746dc29918a61bf6010f9a1b8ff490751122be22). The new reusable input is that a block system must **tile the consecutive wild orbit indices**, not just satisfy degree congruences. The inspiration was the [Rule 30 ordered-wing rigidity](https://app.slack.com/archives/C0CR5PHT4LR/p1796978051260679): align the shifted local structures and retain the entire collection of shifts.

## What a block size would have to tile

Let $e=3^\ell-1$, $m=3e/2$, and $J_e$ be the reciprocal monic Gauss polynomial
$$
J_e(x)=x^m\,{}_2F_1(-m,1/2-m;1/2-4e/3;1/x).
$$
By the [wild ternary polygon](https://github.com/eliottcassidy2000/math/commit/fd3d40af7acee02a615c62f869ae2aa71679eb84), over $\mathbb Q_3$ each factor of degree $3^i$ for $1\le i\le\ell$ is unique and totally ramified. Inertia therefore acts transitively on each such set of roots. Its normal wild subgroup has quotient of order prime to 3 ([local inertia filtration](https://math.stanford.edu/~conrad/252Page/handouts/galoisrep.pdf#page=29)), so it is still transitive: the number of its equal-size suborbits divides both $3^i$ and the order of the tame quotient. Denote these wild orbits by $O_i$.

Suppose the rational group is transitive and has an invariant block system with block size $b$. Let $C$ be a wild orbit on blocks, of length $3^j$. Each $O_i$ maps entirely to one such orbit, and for every block in that orbit it contributes exactly $3^{i-j}$ roots. Thus for each $C$,
$$
b=\sum_{i:O_i\mapsto C}3^{i-j}.
$$
The exponents on the right are distinct. In particular every ternary digit of $b$ is 0 or 1, and if $D(T)$ is its digit polynomial, the orbit $C$ receives exactly the translates of its support by $j$. Different block orbits cannot have the same $j$, as they would require the same $O_i$. Therefore the digit polynomial and the block-orbit polynomial factor the consecutive string:
$$
D(T)\sum_C T^{j(C)}=T+T^2+\cdots+T^\ell.
$$
This is necessary, not asserted sufficient. In particular, for **prime** $\ell$, the right side factors as $T\Phi_\ell(T)$, and the only proper possible nontrivial sizes are $3$ and $(3^\ell-1)/2=m/3$. For $\ell=4$, use $T(1+T)(1+T^2)$: the possible sizes are $3,4,10,12,30,40$. These statements concern the shape of every possible global block system, not the decomposition of the polynomial over $\mathbb Q_3$ itself.

## Exact certificates

At $p>8e$ the Gauss polynomial is squarefree integral of full degree (the [good-prime chart](https://github.com/eliottcassidy2000/math/commit/71f8e779a59bf7bef77115a24dfe5aeaf46ded1)). Frobenius acts with cycle lengths given by the factor degrees. A rational factor degree must be a subset sum of these degrees and, independently, a subset sum of the wild degrees $3^1,\ldots,3^\ell$. In each row the indicated first prime has **no common proper nonzero degree**, proving transitivity.

| $e$ | degree | irreducibility prime and Frobenius type | pure prime cycle | odd inertia |
|---:|---:|:---|:---|:---|
| 8 | 12 | $71:(4,8)$ | $5$ from $79:(1,2,4,5)$ | $4$-cycle at 43 |
| 26 | 39 | $229:(1,1,13,24)$ | $31$ from $251:(2,6,31)$ | transposition at 199 |
| 80 | 120 | $661:(5,13,13,16,33,40)$ | $73$ from $659:(1,3,4,4,9,26,73)$ | transposition at 631 |
| 242 | 363 | $1949:(5,45,99,214)$ | $11$-cycle at 1873 | $10$-cycle at 1879 |

For the first three rows, power Frobenius to kill all other cycles. A pure prime cycle of length $q$ larger than each allowed block size and not divisible by any of them precludes all blocks, by the [pure-cycle block observation](https://github.com/eliottcassidy2000/math/commit/746dc29918a61bf6010f9a1b8ff490751122be22): it either sits in one block or moves whole blocks of size dividing its length. (Here $\ell=2,3,4$ respectively.) For $e=242$, $\ell=5$, so only sizes 3 and 121 remain; the prime 11-cycle kills size 3. On three blocks of size 121, Frobenius at 1949 cannot fix every block (the 214-cycle is too long), cannot act as a 3-cycle (not all lengths are divisible by 3), and cannot act as a transposition (the odd cycles would all lie in its one fixed block, but their lengths sum to $5+45+99=149>121$). This gives primitivity without searching for a long cycle in degree 363.

The [tame seam](https://github.com/eliottcassidy2000/math/commit/b4dcef1cf913cde3250bb0a052ece25f762844cc) gives the displayed pure inertia cycles, with $h=(8e+3-p)/6$ and $p>5e$. [Jordan's theorem](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/primitive-permutation-groups-containing-a-cycle/BBF3021D8434AD2C0BB0D3D6CE637008) now puts the alternating group inside each primitive group, and even-length inertia provides an odd permutation. The degree-363 conclusion uses the wild tiling, one unramified cycle census and two modest local inertia permutations. None of these statements proves an all-$e$ result or the planar Jacobian conjecture.

The standalone replay forms $J$ by the terminating recurrence and determines exact factor-degree multiplicities by the gcd with $X^{p^d}-X$, removing each extracted degree before the next step. The 40-bit convolution slots cannot carry into a neighbor under the explicit replay bound. The tame-prime and subset-sum tests use exact integers.

```js
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
function modtype(e,p){
 if(!prime(p)||p<=8*e)throw Error('good prime');
 const n=3*e+1,m=n>>1,delta=n&1,mod=x=>(x%p+p)%p,inv=new Int32Array(p);inv[1]=1;
 for(let k=2;k<p;k++)inv[k]=mod(-Math.floor(p/k)*inv[p%k]);
 const b=mod((1-2*m-2*delta)*inv[2]),c=mod((3-8*e)*inv[6]),F=[1];
 for(let j=1;j<=m;j++)F.push(mod(mod(F[j-1]*(j-1-m))*mod(b+j-1)*mod(inv[mod(c+j-1)]*inv[j])));
 const trim=f=>{while(f.length&&!f.at(-1))f.pop();return f;};
 if(2*m*(p-1)**2>=2**40)throw Error('packing');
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
 while(f.length-1>=2*d){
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
 if(f.length>1)ds.push(f.length-1);
 if(ds.reduce((a,b)=>a+b)!==m)throw ds;
 return ds;
}
const rows=[
 [8,71,[4,8],79,[1,2,4,5],5,43,4],
 [26,229,[1,1,13,24],251,[2,6,31],31,199,2],
 [80,661,[5,13,13,16,33,40],659,[1,3,4,4,9,26,73],73,631,2],
 [242,1949,[5,45,99,214],null,null,11,1879,10]
];
function sumsets(D){let S=new Set([0]);for(const d of D)S=new Set([...S,...[...S].map(x=>x+d)]);return S;}
for(const [e,p,A,q,B,j,w,h] of rows){
 const m=3*e/2,D=[];for(let a=3;a<=m;a*=3)D.push(a);
 if(String(modtype(e,p))!==String(A))throw ["irreducibility type",e];
 const W=sumsets(D),R=sumsets(A);
 if([...W].some(d=>0<d&&d<m&&R.has(d)))throw ["shared degree",e];
 if(!prime(j)||j>m-3||!prime(w)||w!==8*e+3-6*h||w<=5*e||h%2)throw ["inertia",e];
 if(q!==null){
  if(String(modtype(e,q))!==String(B)||B.filter(x=>x%j===0).length!==1||!B.includes(j))throw ["Jordan type",e];
 }else{
  const v=8*e+3-6*j,b=m/3;
  if(!prime(v)||v<=5*e||j<=3||j%3===0||Math.max(...A)<=b||A.filter(x=>x%2).reduce((a,b)=>a+b,0)<=b||A.every(x=>x%3===0))throw ["blocks",e];
 }
}
console.log("7 exact factor patterns and all four Galois certificates");
```
