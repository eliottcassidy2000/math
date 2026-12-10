# Erdős #7: seven extras require doubles at both 5 and 7

**Proved.** In a distinct odd cover with \(v_3(\operatorname{lcm})\le2\), every live leaf with seven extra labels must have two extras at each of 5 and 7. This closes the last type \((2,1)\) placement from [the single-repeat localization](erdos7_single_seven_repeat_seven_extra_geometry_erdos_20261210.md). Type \((2,2)\) remains, and [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7) remains open.

## 1. Two complementary missing-label regions

Recall the last \((2,1)\) chart. After the pure cuts at 25 and 125, the wider 5-row has absolute mass \(25/125\) and lies only in the two double columns. The narrower 5-row has mass \(9/125\) and lies in all five columns. Align the second digits, as in the preceding proof, so the narrow suffix set is a subset of the wide suffix set. Mod 49 cuts one double column but not the other. Call the untouched double column the target of column compression.

There are two regions with only one admissible original 5-row:
* \(V\), the wider-only suffixes in both double columns, of weights \(112,96\) in units of \(1/6125\). In the untouched column the compressed depths are \((E_5,E_7)=(1,\mathrm{full}^+)\); in the other column they are \((1,0)\).
* \(N\), the three single columns, containing only the narrower row, of combined weight \(189\), with compressed law \((\mathrm{restricted}^+,0)\).

Fix a late stage \(p=11,13,17,19,23,29,31\). Mark \(5p\) and \(5rp\) for \(r<p\) in \(\{11,13,17,19,23\}\). Each marked cofactor has at most one label. If it specifies the wider 5-row, it is absent on \(N\); if it specifies the narrower row, it is absent on \(V\). A missing label or a label outside the two rows can be assigned to either choice as a relaxation. The baseline fully compressed comparison incorrectly allows every marked cofactor on both regions. Removing these particular terms saves enough to close the chart.

## 2. Compression with the marked exclusions

First eliminate earlier late coordinates by the same conditional comonotone comparison as in the five-cell proof. Mark presence of a preceding factor \(r\) by \(E_r\ge1\). At fixed values of the late comparison variables, the loss hinge is increasing and convex in the weighted tag sum. Keep the specified absences on \(V,N\) when compressing the early coordinates.

For the first-row merge, both broad and narrow virtual top cells still contain every contribution that was originally possible at that suffix: where only one row is present, do not invent the absent marked terms. For the subsequent 7-digit merge, the target double column admits all 5 suffixes available from a source column. Where the source is single, the target admits all of its marked terms, possibly more; where both were double, availability of the two original 5 rows depends only on the same 5 suffix. Thus the wildcard baseline for the movable 7-dependent terms at the target is at least that at the source. All marked terms have no 7-tag.

For the second 5-digit merge, choose the pristine branch inside the common narrow suffix set. On a double column this target has both original rows and therefore all the marked terms of 5-depth one; on a single column the only original row is unchanged. Again the fixed baseline at the target is at least that at each admitted source. On \(V\) the maximum 5-depth after the move is exactly 1; depth-two and deeper terms have moved to the common branch. On \(N\) the usual restricted geometric law holds. Deeper 7-digit moves on the target column and deeper 5-digit moves on the pristine branch preserve the marked conditions. These comparisons use increasing convex increments (if \(B\ge A\), then \(\Phi(B+t)-\Phi(B)\ge\Phi(A+t)-\Phi(A)\)), followed by superadditivity of increments at a common baseline. In particular we need not incorrectly merge across a missing marked term with a *smaller* baseline.

## 3. Exact clipped savings

Let \(D=(1+E_5)(1+E_7)\prod_{11\le r<p}(1+E_r)\). On either marked region, an omitted \(5p\) term saves \(1/p\) before clipping, and an omitted \(5rp\) term saves \(1/p\) if \(E_r\ge1\). Keep their joint flags along with \(D\). If \(k\) omissions on a comparison state match their late flags, the saving from the original hinge is exactly
\[
 \frac{\min\bigl((D/(p-1)-\delta_p)_+,\, k/p\bigr)}{1-\delta_p}.
\]
For each subset assign its constituent marks to be absent on \(V\), and assign the complement to be absent on \(N\). Compute the two weighted savings **before** minimizing over this assignment; they do not have separate minima that can occur simultaneously. For stages after 31 take zero saving. Rounding the state weights down gives a lower bound, since the saving is nonnegative, and no lower bound is used for states dropped by truncation.

The exact replay certifies absolute saving at least \(3791777543716322807343/10^{24}>.0037917\). This subtracts from the previous comparison upper of \((631/6125)\cdot 0.880659864738888462025422<.0907260\), leaving less than .0869343. The smooth survivor is at least
\[
 631/6125-1/700-1/1050-(1/24-1/35)>.0875442
\]
as in the last chart. The strict gap excludes it. The final remaining seven-extra type is \((2,2)\), still with no coprime-composite extra.

## Exact replay of the lower correction

The base upper bound is inherited from the previous exact replay. Here run just the \(V,N\) mixture weights through prime 31, propagating flags for the five tracked earlier primes. The final comparison floors each stage's saving and compares integers. There is no prime-tail subtraction: the tail is unchanged from the previous upper bound.

~~~js
const table={"11":290,"13":330,"17":250,"19":225,"23":275,"29":285,"31":270,"37":250,"43":285,"47":265,"53":305,"59":275,"61":270,"67":245,"71":285,"73":330,"79":310,"83":295,"89":275,"97":330,"101":320,"127":255,"149":325,"257":280,"499":260,"997":260};
function replay(table,lo,hi,A,B,doub,mark=-1){
const Y=100000,M=8192,E=16,W=10n**24n;
const composite=new Uint8Array(Y+1),primes=[];
for(let p=2;p<=Y;p++)if(!composite[p]){
 primes.push(p);if(p*p<=Y)for(let n=p*p;n<=Y;n+=p)composite[n]=1;
}
const b=BigInt(primes.length-1);
if(primes.length!==9592||11n**9n>=b*4n**9n)throw Error("prime count or tail log");
const cd=(n,d)=>(n+d-1n)/d;
const frac=(n,d=1n)=>[n,d],add=([n,d],[v,e])=>[n*e+v*d,d*e],
 mul=([n,d],[v,e])=>[n*v,d*e],sub=([n,d],[v,e])=>[n*e-v*d,d*e],
 sc=([n,d],z)=>[n*z,d];
const acc=(p,mode)=>[125n,mode===2?A:B]; // 1 / surviving axis mass
const shifted=(p,z,m)=>{
 const S=p-1n, a=z*S+1n;
 if(m===1)return [a,S];
 return [z**3n*S**3n+3n*z*z*S*S+3n*z*(p+1n)*S+(p*p+4n*p+1n),S**3n];
};
const moment=(mode,p,m)=>{
 if(mode===0)return frac(1n);
 const v=frac(2n**BigInt(m));
 if(mode===3)return v;
 if(mode===1)return shifted(p,2n,m);
 const [d,e]=acc(p,mode),t=frac(d,e*p*p);
 return add(v,mul(t,sub(shifted(p,3n,m),v)));
};
const prob=(mode,p,e)=>{
 if(mode===0)return frac(e===0?1n:0n);
 if(mode===3)return frac(e===1?1n:0n);
 if(e===0)return frac(0n);
 if(mode===1)return frac(p-1n,p**BigInt(e));
 const [a,b]=acc(p,mode);
 if(e===1)return frac(b*p*p-a,b*p*p);
 return frac(a*(p-1n),b*p**BigInt(e+1));
};
const mix=mark===0?[[112n,3,1],[96n,3,0]]:mark===1?[[189n,4,0]]:[[7n*A,2,1],[7n*B,0,1],[(doub?6n:7n)*A,2,0],[(doub?21n:20n)*B,4,0],[(doub?6n:7n)*B,0,0]]; const Href=mix.reduce((s,u)=>s+u[0],0n);
const joint=m=>{
 let Q=frac(0n);
 for(const [w,a,b] of mix)Q=add(Q,sc(mul(moment(a,5n,m),moment(b,7n,m)),w));
 return cd(W*Q[0],Href*Q[1]);
};
let V=new Map(),m1=joint(1),m3=joint(3),T=0n;
for(const [c,a,b] of mix)for(let i=0;i<=E;i++)for(let j=0;j<=E;j++){
 const [n,d]=mul(prob(a,5n,i),prob(b,7n,j)),s=W*c*n/(Href*d);
 if(!s)continue;
 const k=64*(i+1)*(j+1);
 V.set(k,(V.get(k)??0n)+s);
}
const savings=[]; const tracked=[11,13,17,19,23];for(const pp of primes.filter(p=>p>=11)){
 const p=BigInt(pp),h=BigInt(table[pp]??(pp<1000?lo:hi)),c=1000n-h,s=p-1n;
 let a1=0n,a3=0n,H=0n; const len=2**(1+tracked.filter(r=>r<pp).length), S=Array(len).fill(0n);
 for(const [d,w] of V){const z=BigInt(d>>6),v=1000n*z-h*s;a1+=z*w;a3+=z**3n*w;if(v>0n){H+=v*w;const a=p*v,b=1000n*s;for(let t=1;t<len;t++){let k=(t&((d&62)|1)),m=0n;while(k){m+=BigInt(k&1);k>>=1;}const g=b*m;S[t]+=w*(a<g?a:g);}}}
 savings.push([pp,S.map(String),String(c*s*p)]);
 if(mark>=0&&pp>=31)return {savings,Href,W};
 if(a1>m1||a3>m3)throw Error("moments");
 const a=cd((m1-a1)*1000n,c*s),z=cd((m3-a3)*4000000000n,27n*c*h*h*s**3n);
 T+=cd(H,c*s)+(a<z?a:z);
 const den=c*p**BigInt(E+1),weights=[(c*p-1000n)*p**BigInt(E)];
 for(let i=1;i<=E;i++)weights.push(1000n*s*p**BigInt(E-i));
 const N=new Map(),Eeff=Math.min(E, weights.findLastIndex(w=>w*W>=den));
 const idx=tracked.indexOf(pp);
 for(const [d,w] of V)for(let j=0;j<=Eeff&&(d>>6)*(j+1)<=M;j++){
  const k=64*(d>>6)*(j+1)+((d&62)|(idx>=0&&j>0?1<<(idx+1):0));N.set(k,(N.get(k)??0n)+w*weights[j]);
 }
 V=new Map([...N].filter(([,w])=>w>=den).map(([k,w])=>[k,w/den]));
 m1=cd(m1*(c*s+1000n),c*s);
 m3=cd(m3*(c*s**3n+1000n*(7n*p*p-2n*p+1n)),c*s**3n);
}
const tail=cd(32n*m3,27n*b*b*81n*6n);
return {W, T,tail,all:T+tail,Href,savings};}


const [A0,A1]=[0,1].map(m=>replay(table,300,280,25n,9n,true,m));
let total=0n;
for(let i=0;i<A0.savings.length;i++){
 const [p,a0,d0]=A0.savings[i],[q,a1,d1]=A1.savings[i];
 if(p!==q||d0!==d1||a0.length!==a1.length)throw Error("alignment");
 const last=a0.length-1;let min=null;
 for(let j=0;j<=last;j++){
  const x=A0.Href*BigInt(a0[j])+A1.Href*BigInt(a1[last-j]);
  if(min===null||x<min)min=x;
 }
 total+=min/(6125n*BigInt(d0));
}
if(total!==3791777543716322807343n)throw Error(String(total));
const W0=10n**24n;
// Use denominator 29400 for the three exact smooth charges and the reference.
const D=29400n;
const L=631n*D-(D/700n+D/1050n+D/24n-D/35n)*6125n;
const late=880659864738888462025422n*631n-6125n*total;
if(late*D>=L*W0)throw Error("does not close");

~~~
