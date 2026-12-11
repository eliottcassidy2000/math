# Eight crossed prime-power irreducibility certificates for Orevkov leading polynomials

The [prime-power shifted hull](https://github.com/eliottcassidy2000/math/commit/2baa657f351ead2a75adf9df8946a955f6ef0456) gives a short list of candidate degrees at the base prime. Cross it with a second local hull. Here are eight parameter certificates with \(n=p^k\); the largest reaches \(n=41^{16}\), with
\[
 e=21{,}253{,}010{,}304{,}884{,}351{,}448{,}810{,}880,\qquad
 \deg J_e=31{,}879{,}515{,}457{,}326{,}527{,}173{,}216{,}320.
\]
All refer to the leading polynomial, not to an exclusion or resolution of the planar Jacobian problem.

| \(n\) | Shifted base prime | Second prime | Proper degree candidates after complements |
|---|---:|---:|---:|
| \(41^{16}\) | 41 | 3 | 63 |
| \(61^8\) | 61 | 3 | 15 |
| \(151^8\) | 151 | 3 | 15 |
| \(173^8\) | 173 | 3 | 15 |
| \(151^5\) | 151 | 2 (shifted) | 3 |
| \(43^5\) | 43 | 3 | 3 |
| \(139^4\) | 139 | 3 | 3 |
| \(193^4\) | 193 | 3 | 3 |

In the \(41^{16}\) case the 41-adic widths, in slope order, are
\[
 1412880,\quad56515220,\quad2317124020,\quad
 6711327280024080,\quad268453186203048020,\quad
 11006580634324968820,\quad31879504175581376990123280.
\]
Each width equals its reduced slope denominator. The final block exceeds half the total degree. The six smaller blocks therefore supply just 63 nonempty candidate sums by taking the smaller member of a factor/complement pair. None is a possible degree at 3.

## Why the degree test is exact as an exclusion

On any Newton edge of width w and integral rise h, a local factor can use that valuation only in multiples of \(w/\gcd(w,h)\). It can use at most \(\gcd(w,h)\) such packets. This follows from the ramification denominator in the factor's root field, and applies even when the packets are not themselves irreducible. A rational factor must obey both local constraints, so empty intersection of proper degrees proves irreducibility without identifying all local factors.

The replay computes 3-adic supports by the [reciprocal ternary carry oracle](https://github.com/eliottcassidy2000/math/commit/aad35a70f642a912ebab1183cf99bb8fc4e73676). The other supports use the shifted reciprocal polynomial. For odd n and even e, its highest-degree-down coefficient ratio at index t is, up to sign,
\[
 \binom mt(2/3)^t\prod_{s<t}\frac{D+3s}{3+2s},
 \qquad m=(n-1)/2,\quad D=(e+6)/2 .
\]
In the shifted digit oracle replace each valuation progression by a consecutive factorial interval by choosing its starting residue modulo a prime power exceeding all progression terms. At odd primes, the carries for \(t+(m-t)\), \(A+t\) and \(G+t\) enter with signs \(+,+,-\); the digit-sum corrections from the two factorial intervals cancel. At 2 the denominator is a unit, so the binary support cost includes \(2t-s_2(t)\) in addition to the two carry counts. The oracle keeps both extreme contacts. A separate direct coefficient scan checks 300 smaller shifted hulls before computing the eight certificates.

For each second-prime membership test, order packet sizes descending, prune by the remaining total and gcd, and test every possible multiplicity left after those bounds. The program never expands a polynomial or enumerates the degree-sized array for any of the eight large cases.

## Exact replay (JavaScript)

```js
const abs=x=>x<0n?-x:x;
function probe(n,L,R){
 let digit=[];for(let a=n;a;a/=3n)digit.push(Number(a%3n));
 let st=[{v:0n,lo:0n,hi:0n},null,null],p=1n;
 for(const nd of digit){const out=[null,null,null];
  for(let c=0;c<3;c++)if(st[c])for(let a=0;a<3;a++)for(let b=0;b<3;b++){
   const u=2*a+b+c-nd;if(u<0||u%3)continue;const d=u/3;
   const j=BigInt(a)*p,v=st[c].v+L*j+R*BigInt(a+b);
   const lo=st[c].lo+j,hi=st[c].hi+j,old=out[d];
   if(!old||v<old.v)out[d]={v,lo,hi};
   else if(v===old.v)out[d]={v,lo:lo<old.lo?lo:old.lo,hi:hi>old.hi?hi:old.hi};
  }st=out;p*=3n;
 }return st[0];
}
function vals(n){
 const fact=x=>{let v=0n;for(;x>=3n;){x/=3n;v+=x;}return v;};
 const V=j=>j+fact(n)-fact(n-2n*j)-fact(j);
 const q=n/2n;
 let calls=0;
 function hull(a,b){
  if(a===b)return [[a,V(a)]];
  const u=V(a),v=V(b),dx=b-a,dy=v-u;
  const z=probe(n,3n*dx-2n*dy,dx);calls++;
  const p=z.lo,s=z.hi;
  if(p===a&&s===b)return [[a,u],[b,v]];
  const l=hull(a,p),r=hull(s,b);return p===s?l.concat(r.slice(1)):l.concat(r);
 }
 return {H:hull(0n,q),calls};
}


const gcd=(a,b)=>{b=abs(b);while(b){const t=a%b;a=b;b=t;}return abs(a);};
function packet3(n){
 const {H}=vals(n);
 return H.slice(1).map(([x,y],i)=>{const w=x-H[i][0], rise=y-H[i][1], d=gcd(w,rise);return [w/d,d];});
}
function packet5(k){
 const N=5n**BigInt(k), m=(N-1n)/2n;let t=0n, b=[];
 for(let i=1;i<=k;i++)if(i%6>=4||i%6===0){
  const q=(5n**BigInt(i)-1n)/2n;b.push([q-t,1n]);t=q;
 }if(t<m)b.push([1n,m-t]);return b;
}
function merge(B){
 const m=new Map();for(const [u,v] of B)m.set(u,(m.get(u)??0n)+v);
 return [...m].sort((a,b)=>a[0]>b[0]?-1:1);
}
function member(b){
 b=merge(b);let rs=Array(b.length+1).fill(0n), g=rs.slice();
 for(let i=b.length-1;i>=0;i--){rs[i]=rs[i+1]+b[i][0]*b[i][1];g[i]=gcd(g[i+1],b[i][0]);}
 function rec(n,i){
  if(n===0n)return true;if(n<0n||i===b.length||n>rs[i]||n%g[i]!==0n)return false;
  const [w,v]=b[i];let lo=n<=rs[i+1]?0n:(n-rs[i+1]+w-1n)/w, hi=n/w<v?n/w:v;
  for(let z=lo;z<=hi;z++)if(rec(n-z*w,i+1))return true;return false;
 }
 return n=>rec(n,0);
}

function shiftPack(P,n){
 const p=BigInt(P), m=(n-1n)/2n,e=(n-1n)/3n,D=(e+6n)/2n,E=3n;
 let Q=1n, levels=0;while(Q<=D+3n*m||Q<=E+2n*m){Q*=p;levels++;}
 const inv=(a,m)=>{let r=a,t=m,u=1n,v=0n;while(t){const z=r/t;[r,t]=[t,r-z*t];[u,v]=[v,u-z*v];}
 if(r!==1n)throw Error("inverse");return (u%m+m)%m;};
 const A=D*inv(3n,Q)%Q-1n,U=P===2?0n:E*inv(2n,Q)%Q-1n;
 function probe(u,v){
  let st=[{c:0n,a:0n,b:0n},null,null,null,null,null,null,null],power=1n;
  for(let l=0;l<levels;l++){
   const next=Array(8).fill(null), md=Number(m/power%p), ad=Number(A/power%p),ud=Number(U/power%p);
   for(let k=0;k<8;k++)if(st[k])for(let x=0;x<P;x++)for(let y=0;y<P;y++){
    if((x+y+(k&1))%P!==md)continue;
    const c0=+(x+y+(k&1)>=P),c1=+(ad+x+(k>>1&1)>=P),c2=P===2?0:+(ud+x+(k>>2&1)>=P);
    const i=c0+2*c1+4*c2,X=BigInt(x)*power,C=st[k].c+v*BigInt(c0+c1-c2-(P===2?x:0))+(P===2?2n*v-u:-u)*X;
    const l=st[k].a+X,r=st[k].b+X,b=next[i];
    if(!b||C<b.c)next[i]={c:C,a:l,b:r};
    else if(C===b.c){if(l<b.a)b.a=l;if(r>b.b)b.b=r;}
   }
   st=next;power*=p;
  }
  if(!st[0])throw Error("end");return st[0];
 }
 const digs=x=>{let r=0n;for(;x>0n;x/=p)r+=x%p;return r;};
 const V=x=> (P===2?2n*x:0n)+(digs(x)+digs(m-x)-digs(m)+digs(A)-digs(A+x)-(P===2?0n:digs(U)-digs(U+x)))/(p-1n);
 function hull(a,b){
  if(a===b)return [[a,V(a)]];
  const s=V(a),t=V(b),z=probe(t-s,b-a);
  if(z.a===a&&z.b===b)return [[a,s],[b,t]];
  if(z.a<a||z.b>b)throw Error("outside");
  const l=hull(a,z.a),r=hull(z.b,b);return z.a===z.b?l.concat(r.slice(1)):l.concat(r);
 }
 const H=hull(0n,m);
 return H.slice(1).map(([x,y],i)=>{const w=x-H[i][0], rise=y-H[i][1], d=gcd(w,rise);return [w/d,d];});
}

function brutePacket(P,n){
 const p=BigInt(P), m=(n-1n)/2n, e=(n-1n)/3n,D=(e+6n)/2n;
 const val=x=>{if(x===0n)throw Error("zero");let v=0n;while(x%p===0n){x/=p;v++;}return v;};
 let v=0n,H=[];
 for(let x=0n;x<=m;x++){
  if(x)v+=val(m-x+1n)-val(x)+val(D+3n*(x-1n))-val(3n+2n*(x-1n))+(P===2?1n:0n);
  while(H.length>=2){const [a,b]=H.at(-2),[c,d]=H.at(-1);
   if((d-b)*(x-c)<(v-d)*(c-a))break;
   H.pop();
  }
  H.push([x,v]);
 }
 return H.slice(1).map(([x,y],i)=>{const w=x-H[i][0],d=gcd(w,y-H[i][1]);return [w/d,d];});
}
const canon=B=>B.map(z=>z.join("/")).join(",");
let checked=0;
for(let e=2n;e<=100n;e+=2n)for(const p of [2,5,7,11,17,31]){
 const n=3n*e+1n;
 if(canon(brutePacket(p,n))!==canon(shiftPack(p,n)))throw Error("small full hull: "+[p,n]);
 checked++;
}

const cases=[[41,16,3],[61,8,3],[151,8,3],[173,8,3],[151,5,2],[43,5,3],[139,4,3],[193,4,3]];
const small=[];
for(const [p,k,q] of cases){
 const n=BigInt(p)**BigInt(k),m=(n-1n)/2n,B=shiftPack(p,n),C=q===3?packet3(n):shiftPack(q,n), M=member(C);
 let rows=[0n];for(const [w,d] of B){const next=[];if(d>1000n)throw Error("large");
 for(let j=0n;j<=d;j++)for(const x of rows)if(x+j*w<=m/2n)next.push(x+j*w);rows=next;}
 const proper=rows.filter(Boolean), S=proper.filter(M);if(S.length)throw Error("intersection");
 const datum={p,k,q,e:String((n-1n)/3n),m:String(m),B:B.map(z=>z.map(String)),C:C.map(z=>z.map(String)),proper:proper.map(String)};
 small.push(datum);
}
if(checked!==300||small.length!==8||small[0].proper.length!==63)throw Error('certificate');

```
