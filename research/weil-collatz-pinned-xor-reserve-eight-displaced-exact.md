# Eight fresh displaced products are necessary and sufficient after the pinned XOR reserve

The original fourteen reads and the specific reserve at phases (2944,1472,1516) stay fixed. The exact additional cost drops from [nine centered reads](https://github.com/eliottcassidy2000/math/blob/1fa43cdd748d2f5a295408cc233eef000e8a9161/research/weil-collatz-two-lie-nine-centered-physical-reads.md) to **eight arbitrary physical products** within the same square, for 25 total reads. Hence the one-read gain from displacement also holds with the reserve pinned. The [unpinned cost 23](https://github.com/eliottcassidy2000/math/blob/0b7d61b2f8ad0b8164c8ecb80391abc617181939/research/collatz-physical-two-error-bank-optimal-nine-in-full-square.md) remains a different optimization.

For the lower bound allow every integer product from 1 to the square of the side, even if it cannot factor inside the square, and even if it is already part of the pinned bank. Sweeping the multiples of all twenty named moduli gives the exact parity word, constant on each interval after processing simultaneous threshold events. Projecting onto the eleven outstanding pair requirements leaves 104 nonzero masks. A demand state records coverage at levels one and two; at most two uses of any identical mask can help. The exact capped-inventory recurrence excludes seven even in the enlarged menu.

For the upper bound, four different masks each have two fresh products with exact in-square factors. Their products are checked below, together with all 190 pair distances. Factoring was only a discovery step; the proof uses the displayed integer multiplications. Distinct physical queries, not distinct masks, are required.

```js
function inputs(){const a=[164,184,84,124,94,144,104,129,59,64],v=6144n*1373n+1n,R=2124n*v-895n,N=v*R;
const mod=(x,p)=>(x%p+p)%p;
const m=a.map(c=>(BigInt(c)*N-mod(BigInt(c)*1229n-4n*1227n,6144n))/4n);m.push(...m.map(x=>x+12n));
const W=(y,c=0)=>m.reduce((w,d,h)=>w|Number((BigInt(y)*N/4n+BigInt(c))/d&1n)<<h,0);
const data=[[3612,0],[4032,0],[5704,0],[6016,-376],[6136,0],[6192,-387],[7176,0],[7224,0],[7316,0],[7316,-165],[7488,0],[7544,0],[7708,0],[7708,25]];
const res=[2944,1472,1516];const bit=(u,i,j)=>((u>>i)^(u>>j))&1;
const S=[];for(let y=4;BigInt(y/4)*v<=R;y+=4)if(!data.some(([z,c])=>y===z&&c===0)&&!res.includes(y))S.push([y,W(y)]);
return {a,v,R,N,m,W,data,res,bit,S};}
function solve(B,F,D,n){let Q=new Map([[0,[]]]);for(let [b,choices] of B){let T=new Map(Q);for(let [key,L] of Q){let one=key&F,two=key>>n;for(let j=0;j<choices.length;j++){let z=(one|b)|((two|(one&b&D))<<n);if(z===((two<<n)|one))break;one=z&F;two=z>>n;let old=T.get(z);if(!old||old.length>L.length+j+1)T.set(z,[...L,...choices.slice(0,j+1)]);}}Q=T;}return Q.get(F|(D<<n));}
const {R,N,m,W,data,res}=inputs();
const P0=[...data,...res.map(y=>[y,0])].map(([y,c])=>BigInt(y)*N/4n+BigInt(c));
const dd=(B,i,j)=>B.reduce((s,p)=>s+Number((p/m[i]^p/m[j])&1n),0);
let A=[];
for(let i=0;i<20;i++)for(let j=0;j<i;j++){const d=5-dd(P0,i,j);if(d>0)A.push([i,j,d]);}
const n=A.length,F=(1<<n)-1,D=A.reduce((s,[,,d],i)=>s|((d===2)<<i),0);
const mask=w=>A.reduce((s,[i,j],k)=>s|((((w>>i)^(w>>j))&1)<<k),0);
const E=[],Q=R*R;
for(let i=0;i<20;i++)for(let j=1n;j*m[i]<=Q;j++)E.push([j*m[i],1<<i]);
E.push([Q+1n,0]);E.sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0);
const stock=new Map();let w=0;
for(let i=0;i<E.length;){
 const at=E[i][0];while(E[i]?.[0]===at)w^=E[i++][1];
 if(i===E.length)break;
 const b=mask(w);if(b)stock.set(b,(stock.get(b)??0n)+E[i][0]-at);
}
const opts=[...stock].map(([b,v])=>[b,v===1n?[b]:[b,b]]);
if(n!==11||D!==1007||stock.size!==104||solve(opts,F,D,n).length!==8)throw Error('ambient bound');
const cert=[["168679489045241924757","10840070979","15560736583"],["168679489045241924761","11208954427","15048637243"],["161122164267229293738","10544861802","15279684769"],["161122164267229293740","10063726370","16010189302"],["209564616094290258640","12705512990","16493990936"],["209564616094290258641","12662234593","16550365937"],["136485285490908116540","9517371620","14340648967"],["136485285490908116541","10448588079","13062557779"]];
const P=cert.map(([p,d,e])=>{
 p=BigInt(p);d=BigInt(d);e=BigInt(e);
 if(d<1n||e<d||e>R||d*e!==p)throw Error('factor');
 return p;
});
const B=[...P0,...P];
if(B.length!==25||new Set(B).size!==25)throw Error('freshness');
for(let i=0;i<20;i++)for(let j=0;j<i;j++)if(dd(B,i,j)<5)throw Error('distance');

```
