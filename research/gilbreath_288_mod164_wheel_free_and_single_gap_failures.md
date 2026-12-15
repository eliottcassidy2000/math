# The 288-gap chart at modulus 164 needs no wheel

Use the same [385 consecutive-prime slots −248…+136](https://github.com/eliottcassidy2000/math/blob/d411b55be90be820373947b731acaa70868ec192/research/gilbreath_288_mod100_twelve_named_mod3_two_rows.md), exterior labels 1294263029 and 1294271389, and only their ordered residues modulo 164. These data force oddness. No internal label or divisibility check is required.

There are **384** increasing lifts. Every one stays inside the actual hot-cell support at all contained depths 245–264 for **each cap 4, 6 and 8**, so every guard covering the actual cap-specific support on the slice also covers this entire arithmetic fiber. No claim is made outside the slice.

**Why just 384.** The least positive gap representatives sum to the fixed anchor span minus exactly one modulus unit. Strict increase means each gap can only gain a nonnegative number of modulus units. Thus the entire fiber consists of putting that one unit at one of the 384 gaps. The replay verifies this slack count and checks all placements.

**A sharp local nonmonotonicity.** Among the even moduli 162…190, **164 is the only one** whose wheel-free fiber introduces no additional cap-four hot cell at the checked depths. At every even modulus from 166 through 188, and also at 162, exactly one lift fails: the unit is moved to the raw gap ending at +103. At modulus 190, a second failing placement ends at −136. This is a scoped census, not a proof that 164 is the smallest modulus if smaller charts have more than one unit of slack.

For example, at 168 the offending lift creates height 8 at (+123,245). A single mod-five exclusion at raw offset +2 cuts that lift, and all other lifts already pass. This separates a guard test from exact raw recovery, just as [Littlewood’s sparse wheel](https://github.com/eliottcassidy2000/math/blob/48e33a22240be7a461c10f9ba2c1b53456f2ac75/research/gilbreath_minimum_named_wheel_exact_fiber_288_and_282.md) measures preservation of the entire raw set.

## Exact replay

The first check enumerates all one-unit transfers and all caps at 164. The second tests cap four on its neighboring modulus range and lists first new hot positions. The prime slicer is repeated so that either can run independently.

```js
console.log((()=>{
function init(){const p=[],P=1294268779,lo=P-14000,hi=P+12000;const bad=new Uint8Array(hi-lo+1);for(let q=2;q*q<=hi;q++){let yes=true;for(let j=2;j*j<=q;j++)if(q%j===0){yes=false;break;}if(!yes)continue;for(let k=Math.ceil(lo/q)*q;k<=hi;k+=q)bad[k-lo]=1;}for(let i=0;i<bad.length;i++)if(!bad[i])p.push(lo+i);const h=p.indexOf(P);return p.slice(h-248,h+137);}
function choices(p,m,anchors,W){let opts=p.map(()=>[]);const as=[...anchors].sort((a,b)=>a-b);for(let i=0;i<as.length-1;i++){let l=as[i],r=as[i+1];opts[l]=[p[l]];for(let j=l+1;j<r;j++){const x=p[j],mn=p[l]+2*(j-l),mx=p[r]-2*(r-j);for(let y=x+Math.ceil((mn-x)/m)*m;y<=mx;y+=m)if(W.every(q=>y%q))opts[j].push(y);}}opts[p.length-1]=[p.at(-1)];return opts;}
function count(opts){let prev=[1n],xs=opts[0];for(let i=1;i<opts.length;i++){let k=0,run=0n;let next=[];for(let y of opts[i]){while(k<xs.length&&xs[k]<y)run+=prev[k++];next.push(run);}prev=next;xs=opts[i];}return prev.reduce((a,b)=>a+b,0n).toString();}
function fold(x){return x.slice(1).map((z,i)=>Math.abs(z-x[i]));}


const A=init(),P=A.slice(1).map((x,i)=>x-A[i]),d0=245,n=A.length;const H=[4,6,8],O=[];
function scan(x,old){const f=new Int32Array(x),rows=[];let max=0,bad=[null,null,null];
 for(let d=1;d<=264;d++){const L=f.length-d+1;if(d>=245){if(!old)rows[d]=f.slice(0,L);else for(let i=0;i<L;i++)for(let h=0;h<3;h++)if(!bad[h]&&f[i]>H[h]&&old[d][i]<=H[h])bad[h]=[i+d-248,d,f[i]];}
 if(d===264)max=Math.max(...f.slice(0,L));for(let i=0;i<L-1;i++)f[i]=Math.abs(f[i+1]-f[i]);}
 return {rows,bad,max};}
const R=scan(P,null).rows;
for(const M of [164]){const Q=P.map(x=>1+(x-1)%M);if(Q.reduce((s,v)=>s+v,0)+M!==A.at(-1)-A[0]){O.push([M,"not-one"]);continue;}const B=[0,0,0],miss=[null,null,null];let mx=0;
 for(let j=0;j<Q.length;j++){Q[j]+=M;const z=scan(Q,R);Q[j]-=M;mx=Math.max(mx,z.max);z.bad.forEach((w,h)=>{if(w){B[h]++;miss[h]??=[j+1-248,w];}});}
 O.push([M,Q.length,B,miss,mx]);}
if(O[0][1]!==384||O[0][2].some(Boolean)||O[0][4]!==4)throw Error('three caps');return O;
})());
console.log((()=>{
function init(){const p=[],P=1294268779,lo=P-14000,hi=P+12000;const bad=new Uint8Array(hi-lo+1);for(let q=2;q*q<=hi;q++){let yes=true;for(let j=2;j*j<=q;j++)if(q%j===0){yes=false;break;}if(!yes)continue;for(let k=Math.ceil(lo/q)*q;k<=hi;k+=q)bad[k-lo]=1;}for(let i=0;i<bad.length;i++)if(!bad[i])p.push(lo+i);const h=p.indexOf(P);return p.slice(h-248,h+137);}
function choices(p,m,anchors,W){let opts=p.map(()=>[]);const as=[...anchors].sort((a,b)=>a-b);for(let i=0;i<as.length-1;i++){let l=as[i],r=as[i+1];opts[l]=[p[l]];for(let j=l+1;j<r;j++){const x=p[j],mn=p[l]+2*(j-l),mx=p[r]-2*(r-j);for(let y=x+Math.ceil((mn-x)/m)*m;y<=mx;y+=m)if(W.every(q=>y%q))opts[j].push(y);}}opts[p.length-1]=[p.at(-1)];return opts;}
function count(opts){let prev=[1n],xs=opts[0];for(let i=1;i<opts.length;i++){let k=0,run=0n;let next=[];for(let y of opts[i]){while(k<xs.length&&xs[k]<y)run+=prev[k++];next.push(run);}prev=next;xs=opts[i];}return prev.reduce((a,b)=>a+b,0n).toString();}
function fold(x){return x.slice(1).map((z,i)=>Math.abs(z-x[i]));}


const P=init(),n=P.length,k=247;
function scan(x,base){
 const F=new Int32Array(x.length);F.set(x);let bad=null,top=0;
 for(let d=1;d<=264;d++){const l=F.length-d+1;if(d>=245){if(!base)r[d]=F.slice(0,l);else for(let i=0;i<l;i++)if(F[i]>4&&r[d][i]<=4){bad??=[i+d-248,d,F[i]];}}for(let i=0;i<l-1;i++)F[i]=Math.abs(F[i+1]-F[i]);}
 return bad;}
const r=[],A=P.slice(1).map((x,i)=>x-P[i]);scan(A,false);const out=[];
for(const M of [160,162,164,166,168,170,172,174,176,178,180,182,184,186,188,190]){
 const B=A.map(x=>1+(x-1)%M),N=B.reduce((s,v)=>s+v,0);if(A.reduce((s,v)=>s+v,0)-N!==M){out.push([M,"skip"]);continue;}
 const bad=[];for(let j=0;j<B.length;j++){B[j]+=M;const w=scan(B,true);B[j]-=M;if(w){const k=247,sign=j<k?1:-1,lo=Math.min(j,k)+1,hi=Math.max(j,k);const veto=[];for(let t=lo;t<=hi;t++)for(const p of [3,5,7,11,13])if((P[t]+sign*M)%p===0)veto.push([t-248,p]);bad.push([j+1-248,w,veto]);}}
 const common=bad.length?bad[0][2].filter(v=>bad.every(b=>b[2].some(q=>q.join()===v.join()))):[];out.push([M,bad.length,bad.map(x=>x.slice(0,2)),common.slice(0,6)]);
}
if(out[2][0]!==164||out[2][1]!==0||out[1][1]!==1||out.slice(3,-1).some(x=>x[1]!==1||x[2][0][0]!==103)||out.at(-1)[1]!==2)throw Error('window');
return out;
})());
```
