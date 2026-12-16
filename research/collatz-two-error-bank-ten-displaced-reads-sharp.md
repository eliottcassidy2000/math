# Ten displaced products sharply repair the twenty-table Collatz board

Keep the original fourteen reads of [the centered board](https://github.com/eliottcassidy2000/math/blob/da2977df624b0c0750eeb60fbe0a8aa8bedfbb0b/research/collatz-physical-two-error-bank-sharp-centered-repair.md) at T=1373. For phases y divisible by four through 7708, allow products (y/4)N+b with integer |b|≤2500. Exactly **ten** fresh reads achieve distance five, and the witness needs only |b|≤23. All factors fit in the original square. No larger phase is needed.

At phase 3612, displacements −1 and −6 both distinguish twins 84 and 129. These are different literal products from one another and from the base center. The witness pairs the ten twins by a perfect matching, with two products per edge, and the replay tests all 190 distances.

For sharpness, each original twin needs two more distinctions. The twin mask of a product changes only at a quotient boundary. Enumerating those boundaries gives every mask in the windows, including the two three-twin masks (at 4032 and 7488). A ternary-state recurrence gives an exact lower bound of ten even if masks can be reused freely. Pick a twin with outstanding demand, take any mask that serves it, and subtract one from every positive demand served. Some read in every feasible multiset serves that chosen twin, so this is exhaustive. This calculation does not claim a lower bound for arbitrary displaced products outside the windows.

```js
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n],v=6144n*1373n+1n,U=2124n*v-895n,N=v*U;
const mod=(x,p)=>(x%p+p)%p;
const m=a.map(x=>(x*N-mod(x*1229n-4n*1227n,6144n))/4n);m.push(...m.map(x=>x+12n));
const base=[[3612,0,"11211062577","12174161419"],[4032,0,"12230250084","12457281452"],[5704,0,"13792614953","15626833882"],[6016,-376,"14608841176","15560736583"],[6136,0,"14837216927","15626833882"],[6192,-387,"15036227487","15560736583"],[7176,0,"16337144513","16597564698"],[7224,0,"16018491489","17040966134"],[7316,0,"16299624757","16960325437"],[7316,-165,"15765420286","17535018754"],[7488,0,"16597564698","17047455144"],[7544,0,"16337144513","17448721862"],[7708,0,"16255618951","17917453517"],[7708,25,"16431430563","17725741884"]];
function evalRows(rows){return rows.map(([y,b,u,w])=>{const P=BigInt(y/4)*N+BigInt(b); u=BigInt(u);w=BigInt(w);if(u<1n||u>w||w>U||P!==u*w)throw Error('factor');return P;});}

const X=[[2624,0,"9622830052","10303839988"],[2624,-2,"9652703191","10271951714"],[2392,0,"9234038203","9788307386"],[2392,1,"7915468563","11418857093"],[3612,-1,"9594502042","14225364161"],[3612,-6,"8975216301","15206907657"],[7316,-13,"16167807409","17098604244"],[7316,23,"15650536058","17663736204"],[6768,0,"15967270943","16016504724"],[6768,-7,"15254604935","16764765235"]];
const P=evalRows([...base,...X]), W=(p,i)=>Number(p/m[i]&1n);
if(new Set(P).size!==24)throw Error('repeat');
const cols=Array.from({length:10},(_,i)=>i);
const twin=p=>cols.filter(i=>W(p,i)!==W(p,i+10));
const distance=(R,i,j)=>R.reduce((d,p)=>d+(W(p,i)^W(p,j)),0);
for(let i=0;i<20;i++)for(let j=0;j<i;j++)if(distance(P,i,j)<5)throw Error('distance');
for(const i of cols)if(distance(P.slice(0,14),i,i+10)!==3)throw Error('twin deficit');
const S=new Map();
for(let y=4;y<=7708;y+=4){
 const z=BigInt(y/4)*N,Q=new Set([z-2500n]);
 for(const d of m){const p=((z-2500n)/d+1n)*d;
  if(p<=z+2500n)Q.add(p);
  if(p+d<=z+2500n)throw Error('two boundaries');
 }
 for(const p of Q){const L=twin(p);if(L.length)S.set(L.join(),L);}
}
const pow=cols.map(i=>3**i), D=new Map();
function f(x){
 if(!x)return 0;if(D.has(x))return D.get(x);
 const r=pow.map(t=>Math.floor(x/t)%3),i=r.findIndex(Boolean);let v=100;
 for(const L of S.values())if(L.includes(i))v=Math.min(v,1+f(x-L.reduce((s,j)=>s+(r[j]?pow[j]:0),0)));
 D.set(x,v);return v;
}
if(f(3**10-1)!==10)throw Error('lower bound');

```
