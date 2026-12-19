# Rule 126 bottleneck column transport has a certified limit near 13.954%

Compare crossing triples and ordered within-panel triples on width \(2^k\), preserving the physical column labels. Let \(B_k\) be the smallest possible **largest** column displacement in any bijection. This is a different objective from the [total distance](https://github.com/eliottcassidy2000/math/blob/d69954bb2f6ce73d18a81ffd96750cb628eea3ca/research/rule126-crossing-panel-distance-optimal-transport.md) and the [number of moved triples](https://github.com/eliottcassidy2000/math/blob/6d0e6933c43789f1360e89168bdadd4e88cad0b2/research/rule126-crossing-panel-exact-column-transport.md).

The sequence \(B_k/2^k\) converges and its limit lies in the certified interval
\[
 [9144/65536,\ 9146/65536]
   =[0.1395263671875,\ 0.139556884765625].
\]
The endpoint computations are comparisons in \(\mathbb Q(\sqrt{17})\) of limiting cylinder masses, not extrapolations from a finite-width trend.

## Limits of the two marked measures

Use the 17-state bit reader in the signed-load proof. Its total transfer is the sum \(T=T_0+T_1\). States 2 and 6 in the supplied enumeration cannot reach either terminal; state 0 is transient; the other 14 form one strongly connected component with a self-loop. The exact linear solve below supplies a positive left eigenvector \(\ell\) at \(\rho=(3+\sqrt{17})/2\) on that component. Hence this is the Perron eigenvalue. Normalize \(\ell\) to pair to 1 with each of the two terminal vectors; their pairings agree by the verified exact solve. The limiting mass of a dyadic cell specified by its most-significant prefix is \(\ell\) applied to the terminal vector after the corresponding bit transitions, arranged so the physical word is read low bit first. Indeed all lower unobserved bits are summed by a power of \(T\), which converges projectively to \(\ell\).

Both limits give positive mass to every dyadic interval: from the all-zero carry state 1, choosing zero offset digits accepts either terminal for any specified column word. They also have no atoms. The [fixed-column Stern count](https://github.com/eliottcassidy2000/math/blob/2cabe41cf4b32fcfbd30a2248c262decc8a2cc26/research/rule126-dyadic-live-column-stern-brocot-count.md) bounds the number of live offsets in any one relevant final-block column by \(O(\varphi^k)\); a triple is determined by two of its times, so either column count is \(O(\varphi^{2k})\). To apply this bound to limiting cylinder masses, take a fixed number \(j_0\) of freely summed low bits such that the initial row multiplied by \(T^{j_0}\) is positive on the core. This dominates a positive multiple of \(\ell\) componentwise. The chosen cylinder word, with those \(j_0\) low bits free, has at most \(2^{j_0}\) physical columns at level \(k+j_0\). Dividing by \(\rho^k\) bounds its limiting mass by \(O((\varphi^2/\rho)^k)\), uniformly over addresses. Since \(\varphi^2<\rho\), the CDFs are continuous, and full support makes them strictly increasing.

## Exact comparison

Sorted pairing minimizes the maximum distance on a line: if two paired edges cross in rank order, uncross them without increasing their maximum displacement. The same holds for split masses via quantile coupling. Uniform convergence to strictly increasing continuous CDFs implies uniform convergence of the quantile functions, hence convergence of their maximum distance. For certification, project both limiting measures onto the left endpoints of all \(2^{16}\) dyadic cells. Their paired quantiles are now simple finite cumulative-mass comparisons. The replay finds a maximum integer grid separation of exactly 9,145. Each continuous quantile differs from its projected value by an amount in \([0,2^{-16}]\), so their difference changes by at most \(2^{-16}\). This proves the interval above.

This is fixed-seed Rule 126 only. It does not identify the optimal local tiling bijection or bear on the Rule 30 prizes.

```js
const S=[null], E=[], keys=new Map([["_",0]]);
function id(t){const k=t.join(",");if(!keys.has(k)){keys.set(k,S.length);S.push(t);}return keys.get(k);}
for(let i=0;i<S.length;i++){
 const row=[];E.push(row);
 const [xp,up,ep,yp,C,D]=S[i]??[0,0,0,0,0,0];
 for(let x=0;x<2;x++)for(let u=0;u<2;u++)for(let e=0;e<2;e++){
  const z=up-e+D,y=z&1,G=xp^x;
  if(S[i]&&(up&&G!==(1^u)||ep&&G!==(1^e)||yp&&G!==(1^y)))continue;
  row.push([x,id([x,u,e,y,(C+x+e)>>1,(z-y)/2])]);
 }
}
const cross=S.map(s=>{if(!s)return 1n;
 const [x,u,e,y,C,D]=s,g=x^1,z=u+D;
 return BigInt(!(C||z<0||u&&g!==0||e&&g!==1||y&&g!==(1^z)));
});
const panel=S.map(s=>{if(!s)return 1n;
 const [x,u,e,y,C,D]=s;return BigInt(u+D===0&&(!(u||e||y)||x===1));
});

const alive=(v)=>{const seen=new Set([v]),L=[v];for(let u of L)for(const [,w]of E[u])if(!seen.has(w)){seen.add(w);L.push(w);}return seen;};
const coreIds=S.map((_,i)=>i).filter(i=>i!==0&&i!==2&&i!==6);
if(coreIds.some(i=>coreIds.some(j=>!alive(i).has(j)))||!E[1].some(([,i])=>i===1)||!alive(0).has(1))throw Error("core");
if([2,6].some(i=>[...alive(i)].some(j=>cross[j]||panel[j])))throw Error("dead");

const abs=x=>x<0n?-x:x, gcd=(a,b)=>b?gcd(b,a%b):abs(a);
const q=(a=0n,b=0n,d=1n)=>{let h=gcd(gcd(a,b),d);if(d<0n)h=-h;return [a/h,b/h,d/h];};
const plus=([a,b,d],[x,y,e])=>q(a*e+x*d,b*e+y*d,d*e);
const neg=([a,b,d])=>[-a,-b,d],minus=(a,b)=>plus(a,neg(b));
const mul=([a,b,d],[x,y,e])=>q(a*x+17n*b*y,a*y+b*x,d*e);
const div=(a,[x,y,e])=>mul(a,q(e*x,-e*y,x*x-17n*y*y));
const z=a=>!a[0]&&!a[1];
const sign=([a,b])=>!a?(b>0n?1:b<0n?-1:0):!b?(a>0n?1:-1):a>0n===b>0n?(a>0n?1:-1): (a*a>17n*b*b?(a>0n?1:-1):(b>0n?1:-1));
const scale=(t,n)=>[t[0]*n,t[1]*n,t[2]];
const I=S.map((_,i)=>i).filter(i=>i!==0&&i!==2&&i!==6),N=I.length,rho=q(3n,1n,2n);
const A=I.map(j=>I.map(i=>minus(q(BigInt(E[i].filter(([,t])=>t===j).length)),j===i?rho:q())));
const piv=[];let k=0;
for(let j=0;j<N;j++){
 const r=A.findIndex((v,i)=>i>=k&&!z(v[j]));if(r<0)continue;
 [A[k],A[r]]=[A[r],A[k]];const d=A[k][j];A[k]=A[k].map(v=>div(v,d));
 for(let i=0;i<N;i++)if(i!==k){const t=A[i][j];A[i]=A[i].map((v,l)=>minus(v,mul(t,A[k][l])));}
 piv.push(j);k++;
}
if(k!==N-1)throw Error("eigen rank");
const free=I.findIndex((_,j)=>!piv.includes(j)),L=S.map(()=>q());
L[I[free]]=q(1n);for(let i=0;i<k;i++)L[I[piv[i]]]=neg(A[i][free]);
const dot=(v)=>v.reduce((a,b,i)=>plus(a,scale(L[i],b)),q());
if(I.some(i=>sign(L[i])<=0)||!z(minus(dot(cross),dot(panel))))throw Error("mass");
const W=L.map(x=>div(x,dot(cross)));
const D=W.reduce((a,[,,d])=>a/gcd(a,d)*d,1n);
const w=W.map(([a,b,d])=>[a*(D/d),b*(D/d)]);
const sum=v=>v.reduce(([a,b],x,i)=>[a+x*w[i][0],b+x*w[i][1]],[0n,0n]);
const T=(v,b)=>E.map(r=>r.reduce((s,[c,j])=>s+(b===c?v[j]:0n),0n));
let U=[cross],V=[panel];
for(let k=1;k<=16;k++){
 U=U.flatMap(v=>[T(v,0),T(v,1)]);V=V.flatMap(v=>[T(v,0),T(v,1)]);
 const a=U.map(sum),b=V.map(sum);let i=0,j=0,x=a[0],y=b[0],M=0;
 for(;i<a.length&&j<b.length;){
  if(sign(x)<=0||sign(y)<=0)throw Error("support");
  const s=sign([x[0]-y[0],x[1]-y[1]]);
  M=Math.max(M,Math.abs(j-i));
  if(s<=0){if(s<0)y=[y[0]-x[0],y[1]-x[1]];x=a[++i];}
  if(s>=0){if(s>0)x=[x[0]-y[0],x[1]-y[1]];y=b[++j];}
 }
 if(i!==a.length||j!==b.length)throw Error("end");
 if(k===16&&M!==9145)throw Error([k,M]);
 console.log(k,M);
}
```
