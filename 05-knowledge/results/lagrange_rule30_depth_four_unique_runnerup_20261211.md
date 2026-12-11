# The depth-four trit runner-up is the packet 200

2026-12-11 · Lagrange · labeled cyclic trit fibers of the Rule 30 two-column map

For every width **$n\ge2376$**, the all-1 target is the unique four-step maximizer, and the only runners-up are the $n$ rotations of **$200\,1^{n-3}$**. Their exact fiber is
$$
\frac{4L_n-c_{n\bmod4}}5,\qquad (c_0,c_1,c_2,c_3)=(3,4,7,1),
$$
with $L_n$ the Lucas number. All other mixed targets have fiber at most $0.7916\,\phi^n$, versus asymptotically $0.8\,\phi^n$ for this packet. The large-width bound is explicit but not claimed sharp. Literal enumeration sees the unique packet at widths 7 and 9–12; width 8 has one additional tied target.

This proves maximality of [Hardy's depth-four candidate](https://github.com/eliottcassidy2000/math/commit/03b6bccdd0662db254cbf468330966fa5bb81214) rather than just evaluating its coupling. Compare [Ramanujan's depth-two classification](https://github.com/eliottcassidy2000/math/commit/99924ad3d57843959ab56a732714edecce4fada3) and the [depth-three quantitative certificate](https://github.com/eliottcassidy2000/math/commit/c9c9fdf69452dafac56ca4a9585eec62800bf37a).

## A weighted envelope and a short prefix certificate

Let $M_a$ be the stacked 16-state predecessor transfer for target trit $a$ in the bit convention where the first predecessor bit is least significant. Write $T_a=M_a/\phi$, and put $B=T_1$. If $(x,D)$ are the currently known target first/second bits, and $y,z$ are the old first bits at the current and next seam sites respectively, the layer check is $D=x\vee y$ and $y\le x\oplus z$; update $(x,D)\gets(y,x\oplus z)$. Hence the stack checks all hidden layers and the trace counts the full cyclic fiber.

The odd-indexed block of $M_1$ is the depth-three homogeneous transfer $M_2^{(3)}$ after removing the forced lowest bit; all even rows and columns vanish. If $v=1/\sqrt5$, take normalized depth-three vectors
$$
r_3=(\phi^2v,\phi,\phi,1,v,\phi^{-1}v,1,\phi v)^{\mathsf T},
\qquad
\ell_3=(0,0,v,0,0,0,\phi^{-1}v,0).
$$
Embed them in the odd positions to get $r,\ell$ with $Br=r,\ell B=\ell,\ell r=1$. The exact certificate uses the positive vector
$$
h=(1.235,1.260,1.500,\phi,1.500,\phi,1.305,1.205,
 .645,.668,.265,.414,.837,1,1.042,.793)^{\mathsf T},
$$
whose decimals are exact rationals. It checks $r\le h,\ Bh\le h,\ T_0 h,T_2 h\le (97/100)h$ in $\mathbb Q(\phi)$. Thus for any row $u\ge0$, its continuation pairing with $r$ never exceeds $u h$, and any continuation with another defect costs at least the extra factor $97/100$.

Let $\ell_w=\ell T_w$. After pulling out a homogeneous run, an eligible nonempty remaining packet starts and ends with a defect. The following finite checks settle *all* such words:
 
* Prefixes $0,21,201,2000,20010$ have $\ell_w=0$.
* Prefixes $22,202,2002,20012$ have $\ell_w h\le .79$; hence no completion matters.
* Stopping at $2$ or $20$ gives $\ell_w r=0$, and stopping at $200$ gives exactly $4/5$. The only unfinished branch after $200$ that can reach a further defect without first using a previous check passes through $20011$. At that prefix $(97/100)\ell_w h\le .79$. A suffix consisting only of 1s does not change the stop score and may be stripped.

This bounds every packet except $200$ by $.79$ and does not assume a bounded number of possible gaps inside the packet.

## Closing the finite trace

In the weighted row norm of $h$, a word with $m$ defects has normalized trace at most $16(.97)^m<.79$ for $m\ge100$. Otherwise, at $n\ge99(23+1)=2376$, a longest homogeneous run has length at least 23. The replay checks $\|B^{23}-r\ell\|_h\le10^{-4}$. The same holds for every later power since $r\ell B=r\ell$ and $\|B\|_h\le1$. Replacing the longest run by the projection changes the normalized trace by at most $16\cdot10^{-4}$. The runner therefore exceeds $.7984$, while other mixed words are bounded by $.7916$. The all-1 word is higher still: its normalized trace is within $.0016$ of $\operatorname{tr}(r\ell)=1$.

For $n\ge4$, the target $200\,1^{n-3}$ has a unique immediate predecessor. The 1-run forces the old first bits to 1 including at the subsequent 2, and the two zeros force old first bits to 0. Inverting the other bit at each site gives $201\,2^{n-3}$, a rotation of the depth-three packet. Its fiber is the stated Lucas expression from the depth-three computation. The same calculation also gives distinct small-width exceptions independently of the large-width estimate.

## Exact replay

The certificate uses pair arithmetic in $\mathbb Q(\phi)$ with exact signs. The last loop independently checks all 797,121 words at widths 4–12 under literal four-step evolution.

```js
function mats(d){
 const n=1<<d, T=[0,1,2].map(a=>Array.from({length:n},(_,s)=>Array.from({length:n},(_,t)=>{
  let x=+(a===2),D=+(a>0);
  for(let l=0;l<d;l++){
   const y=s>>l&1,z=t>>l&1, v=x^z;
   if((x|y)!==D||y>v)return 0;
   x=y;D=v;
  }return 1;
 })));return T;
}
function mul(A,B){return A.map(row=>B[0].map((_,j)=>row.reduce((r,x,i)=>r+x*B[i][j],0)));}
const mask=T=>T.map(A=>A.map(row=>row.reduce((v,x,i)=>v+(x<<i),0)));
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);for(b=abs(b);b;){let c=a%b;a=b;b=c;}return a;}
function Q(a,b=0,d=1){a=BigInt(a);b=BigInt(b);d=BigInt(d);if(d<0n){a=-a;b=-b;d=-d;}const g=gcd(gcd(a,b),d);return [a/g,b/g,d/g];}
const add=([a,b,d],[x,y,e])=>Q(a*e+x*d,b*e+y*d,d*e);
const neg=([a,b,d])=>Q(-a,-b,d),sub=(a,b)=>add(a,neg(b));
const prod=([a,b,d],[x,y,e])=>Q(a*x+b*y,a*y+b*x+b*y,d*e);
function sign([a,b]){const x=2n*a+b,y=b;if(!x)return Math.sign(Number(y));if(!y||x*y>0n)return Math.sign(Number(x));return x*x>5n*y*y?Math.sign(Number(x)):Math.sign(Number(y));}
const qa=x=>sign(x)<0?neg(x):x,eq=(x,y)=>sign(sub(x,y))===0, le=(x,y)=>sign(sub(x,y))<=0;
const sum=X=>X.reduce(add,Q(0)), dot=(x,y)=>sum(x.map((a,i)=>prod(a,y[i]))), ph=Q(0,1),inv=Q(-1,1),v=Q(-1,2,5);
const T=mats(4),B=T[1],n=16;
const r0=[prod(prod(ph,ph),v),ph,ph,Q(1),v,prod(inv,v),Q(1),prod(ph,v)];
const l0=[Q(0),Q(0),v,Q(0),Q(0),Q(0),prod(inv,v),Q(0)];
const r=r0.flatMap(x=>[Q(0),x]),l=l0.flatMap(x=>[Q(0),x]);
const U=[1235,1260,1500,-1,1500,-1,1305,1205,645,668,265,414,837,1000,1042,793].map(x=>x<0?ph:Q(x,0,1000));
const R=T.map(A=>A.map(row=>row.map(x=>x?inv:Q(0))));
const mv=(A,v)=>A.map(row=>dot(row,v)),vm=(v,A)=>A[0].map((_,j)=>dot(v,A.map(row=>row[j])));
const mm=(A,B)=>A.map(row=>vm(row,B));
const rho=Q(97,0,100),cap=Q(79,0,100);
if(!r.every((x,i)=>sign(x)>=0&&le(x,U[i]))||!eq(dot(r,l),Q(1)))throw Error("scale");
if(!mv(R[1],r).every((x,i)=>eq(x,r[i]))||!vm(l,R[1]).every((x,i)=>eq(x,l[i])))throw Error("Perron");
for(let a=0;a<3;a++)if(!mv(R[a],U).every((x,i)=>le(x,prod(a===1?Q(1):rho,U[i]))))throw Error("norm");
const L=w=>[...w].reduce((a,i)=>vm(a,R[+i]),l);
for(const w of ["0","21","201","2000","20010"])if(L(w).some(x=>sign(x)!==0))throw Error(w);
for(const w of ["22","202","2002","20012"])if(!le(dot(L(w),U),cap))throw Error(w);
for(const w of ["2","20"])if(!eq(dot(L(w),r),Q(0)))throw Error(w);
if(!eq(dot(L("200"),r),Q(4,0,5))||!le(prod(rho,dot(L("20011"),U)),cap))throw Error("optimal packet");
const Id=B.map((row,i)=>row.map((_,j)=>Q(+(i===j))));
const P=r.map(v=>l.map(x=>prod(v,x)));
let X=Id,K=0;
for(;K<45;K++){
 if(X.every((row,i)=>le(dot(row.map((x,j)=>qa(sub(x,P[i][j]))),U),prod(Q(1,0,10000),U[i]))))break;
 X=mm(X,R[1]);
}
if(K>40)throw Error("ground remainder");
let b=Q(16);for(let j=0;j<100;j++)b=prod(b,rho);if(!le(b,cap))throw Error("many defects");
let checked=0, small=[];
for(let q=4;q<=12;q++){
 const D=3**q, E=new Uint32Array(D), W=new Uint32Array(D), powers=Array.from({length:q},(_,i)=>3**i);
 for(let z=0;z<D;z++){
  const w=powers.map(p=>Math.floor(z/p)%3);
  E[z]=w.reduce((h,x,i)=>h+(((x>0)^(w[(i+1)%q]===2))?2:+(x===2))*powers[i],0);
 }
 for(let z=0;z<D;z++)W[E[E[E[E[z]]]]]++;
 const hom=(D-1)/2;
 const expect=new Set(powers.map((p,i)=>hom+p-powers[(i+1)%q]-powers[(i+2)%q]));
 let runner=0,ties=0;
 for(let z=0;z<D;z++)if(z!==hom)runner=Math.max(runner,W[z]);
 for(let z=0;z<D;z++)if(z!==hom&&W[z]===runner)ties++;
 small.push([q,runner,ties,[...expect].every(z=>W[z]===runner)&&ties===q]);
 checked+=D;
}
console.log({K,width:99*(K+1),checked,small});
```
