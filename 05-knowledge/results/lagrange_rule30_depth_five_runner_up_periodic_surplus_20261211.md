# At depth five the trit runner-up is 0200, with a positive periodic surplus

2026-12-11 · Lagrange · labeled cyclic trit fibers of the Rule 30 two-column map

For every **$n\ge5771$**, the unique five-step maximizer is $2^n$, and the only runners-up are the rotations of **$\mathtt{0200}\,2^{n-4}$**. The runner's exact count, valid as a packet identity already for every $n\ge13$, is
$$
\frac{4L_n+d_{n\bmod4}}5,\qquad (d_0,d_1,d_2,d_3)=(172,151,168,154).
$$
All other mixed fibers are at most $0.796\,\phi^n$. The limiting ratio $4/5$ is shared by the [depth-four packet](https://github.com/eliottcassidy2000/math/commit/387b9cfb68191dbcf38d27fe3e41c56d1bbee2f3), but the periodic correction is **positive** at depth five, not inherited from its depth-four ancestor. As far as this note proves, the explicit width bound is conservative. In the literal small-width census the runner is already unique up to rotation at widths 7 and 9–12, but at width 8 the largest competitor is instead 47 (four targets).

## Finite envelope for every defect packet

Use the stacked predecessor transfer with 32 states, with the first predecessor bit least significant, as in the depth-four note. For auditing the matrices: with known current layer first/second bits $(x,D)$ and with this layer's hidden first bits $y,z$ at the current and next seam sites, require $D=x\vee y$ and $y\le x\oplus z$, then advance $(x,D)\gets(y,x\oplus z)$. Each legal matrix entry is one, and the cyclic trace counts the entire labeled fiber.

Write $T_a=M_a/\phi$, $B=T_2$, and let $r,\ell$ be its Perron pair normalized by $r_{26}=1$, $\ell r=1$. The left vector vanishes outside states 10 and 26, where its two entries are $1/\sqrt5$ and $1/(\phi\sqrt5)$. Solve $Br=r$ exactly; the certificate verifies all the equations, positivity of $r$, and the left equations independently. A positive vector $h$ (listed as exact rationals in the replay, except for its two $\phi$ entries) satisfies
$$
r\le h,\qquad Bh\le h,\qquad T_0 h,T_1 h\le0.98h.
$$

For a packet $w$ write $\ell_w=\ell T_w$. Up to stripping 2s on either side, every nonempty packet begins and ends with a defect. The exact interval-free prefix checks are:

* Prefixes $1,00,01,021,022,0201,0202,02000,02001$ have $\ell_w h\le0.795$ and therefore bound all their completions.
* The stop scores at $0$ and $020$ satisfy $\ell_w r\le0.795$. The stop at $0200$ gives exactly $4/5$.
* After $02002$, any further defect gives a score at most $0.98\,\ell_{02002}h\le0.795$. Additional 2s alone keep the same packet.

These branches exhaust the prefix tree and give a strict gap from $4/5$ without bounding the length of an internal run. No statistical assumption about Rule 30 words enters the certificate.

## From packet scores to traces

The weighted row norm associated to $h$ bounds a product with $m$ defects by $0.98^m$; its trace is thus at most $32\cdot0.98^m$ after normalization. This is less than $0.795$ for $m\ge200$. For $m<200$ and $n\ge199(28+1)$, a longest run of 2s has length at least 28. Replacing such a run by $r\ell$ changes the normalized trace by at most $0.001$. Specifically the certificate verifies
$$
\sum_i\sum_j |(B^{28}-r\ell)_{ij}|\,h_j/h_i\le 0.001.
$$
This error sum does not increase upon further right multiplication by $B$, since $Bh\le h$. Multiplication by the remaining packet has weighted row norm at most one; diagonal extraction therefore costs at most that same sum, not 32 times it. The all-2 word has trace at least $0.999$ normalized by the same approximation, and the candidate has trace at least $0.799$. This gives the strict ordering.

## Exact Lucas correction

With the unnormalized homogeneous matrix $G=M_2$, direct matrix arithmetic verifies the annihilator
$$
G^{10}(G^2-G-I)(G^4-I)=0.
$$
For packet $0200$ the trace is $\operatorname{tr}(G^{n-4}M_0M_2M_0M_0)$. The Fibonacci sequence combined with a four-periodic sequence has characteristic polynomial $(X^2-X-1)(X^4-1)$, so checking widths 14–19 proves the displayed expression in the full recurrence range; width 13 is a separate check. For example the width-13 packet has 447 predecessors, whereas the four-step packet at the same width has only 416. Thus the exact higher-depth count cannot be obtained merely by transporting the old Lucas correction.

## Replay

The certificate uses integer arithmetic in $\mathbb Q(\phi)$, an exact row-error bound, a literal annihilator check, and a labeled census of all 797,121 words at widths 4–12.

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
const T=mats(5),B=T[2],n=32;
const R=T.map(A=>A.map(row=>row.map(x=>x?inv:Q(0))));
const mv=(A,v)=>A.map(row=>dot(row,v)),vm=(v,A)=>A[0].map((_,j)=>dot(v,A.map(row=>row[j])));
const mm=(A,B)=>A.map(row=>vm(row,B));
function divide([a,b,d],[x,y,e]){return prod([a,b,d],Q(e*(x+y),-e*y,x*x+x*y-y*y));}
function solve(A){
 const X=A.map(r=>r.slice());
 for(let i=0;i<n;i++){
  const p=X.findIndex((r,j)=>j>=i&&sign(r[i]));if(p<0)throw Error('singular'); [X[i],X[p]]=[X[p],X[i]];
  const s=X[i][i]; X[i]=X[i].map(x=>divide(x,s));
  for(let j=0;j<n;j++)if(j!==i){const b=X[j][i];X[j]=X[j].map((x,k)=>sub(x,prod(b,X[i][k])));}
 }return X.map(x=>x[n]);
}
const r=solve(R[2].map((x,i)=>i===26?[...x.map((_,j)=>Q(+(i===j))),Q(1)]:[...x.map((x,j)=>sub(x,Q(+(i===j)))),Q(0)]));
const l=Array.from({length:n},(_,i)=>i===10?v:i===26?prod(inv,v):Q(0));
if(!eq(dot(r,l),Q(1))||!mv(R[2],r).every((x,i)=>eq(x,r[i]))||!vm(l,R[2]).every((x,i)=>eq(x,l[i])))throw Error('Perron');
const fixed=new Map([[6,ph],[10,ph],[26,Q(1)]]);
const rho=Q(98,0,100), cap=Q(795,0,1000);
const H=[103961,106407,124582,99098,115663,141633,0,138869,144523,113350,0,138869,127124,99098,106407,106082,50560,61804,47587,63066,25083,15503,39773,38977,80171,66901,0,89321,102042,89321,76996,67106];
const U=H.map((x,i)=>fixed.get(i)??Q(x,0,100000));
if(!r.every((x,i)=>sign(x)>0&&le(x,U[i])))throw Error('scale');
for(let a=0;a<3;a++)if(!mv(R[a],U).every((x,i)=>le(x,prod(a===2?Q(1):rho,U[i]))))throw Error("norm");
const L=w=>[...w].reduce((a,i)=>vm(a,R[+i]),l);
const terminals=["0","020","0200"];
if(!le(dot(L("0"),r),cap)||!le(dot(L("020"),r),cap)||!eq(dot(L("0200"),r),Q(4,0,5)))throw Error("terminal");
for(const w of ["1","00","01","021","022","0201","0202","02000","02001"])if(!le(dot(L(w),U),cap))throw Error(w);
if(!le(prod(rho,dot(L("02002"),U)),cap))throw Error("many extensions");
const Id=B.map((row,i)=>row.map((_,j)=>Q(+(i===j))));
const P=r.map(v=>l.map(x=>prod(v,x)));
let W=Id,K=0;
for(;K<45;K++){
 const norms=W.map((row,i)=>divide(dot(row.map((x,j)=>qa(sub(x,P[i][j]))),U),U[i]));
 if(le(sum(norms),Q(1,0,1000)))break;
 W=mm(W,R[2]);
}
if(K>=45)throw Error("Perron error");
let a=Q(32);for(let i=0;i<200;i++)a=prod(a,rho);if(!le(a,cap))throw Error("many defects");
console.log({H,K,explicit:199*(K+1)});
const Z=T[0],D=mul(mul(mul(Z,B),Z),Z),E=B.map((r,i)=>r.map((_,j)=>+(i===j))), powers=[E];
for(let k=1;k<=20;k++)powers.push(mul(powers.at(-1),B));
if(!B.every((r,i)=>r.every((_,j)=>powers[16][i][j]-powers[15][i][j]-powers[14][i][j]-powers[12][i][j]+powers[11][i][j]+powers[10][i][j]===0)))throw Error("annihilator");
const Lucas=[2,1];for(let n=2;n<=24;n++)Lucas[n]=Lucas[n-1]+Lucas[n-2];
for(let n=13;n<=19;n++){
 const f=mul(powers[n-4],D).reduce((s,r,i)=>s+r[i],0);
 if(5*f!==4*Lucas[n]+[172,151,168,154][n%4])throw Error("packet count");
}
let checked=0, small=[];
for(let q=4;q<=12;q++){
 const D=3**q,E=new Uint32Array(D),W=new Uint32Array(D),powers=Array.from({length:q},(_,i)=>3**i);
 for(let z=0;z<D;z++){
  const w=powers.map(p=>Math.floor(z/p)%3);
  E[z]=w.reduce((h,x,i)=>h+(((x>0)^(w[(i+1)%q]===2))?2:+(x===2))*powers[i],0);
 }
 for(let z=0;z<D;z++)W[E[E[E[E[E[z]]]]]]++;
 const hom=D-1, expect=new Set(powers.map((p,i)=>hom-2*(p+powers[(i+2)%q]+powers[(i+3)%q])));
 let runner=0,ties=0;
 for(let z=0;z<D;z++)if(z!==hom)runner=Math.max(runner,W[z]);
 for(let z=0;z<D;z++)if(z!==hom&&W[z]===runner)ties++;
 small.push([q,W[hom],runner,ties,[...expect].every(z=>W[z]===runner)&&ties===q]);checked+=D;
}
console.log({checked,small});

```
