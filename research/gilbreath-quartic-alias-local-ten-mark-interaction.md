# The quartic alias switch is pairwise globally but ten-way locally

The [joint alias rule](https://github.com/eliottcassidy2000/math/commit/deb4b6d11e381fd53c96c1d680450f42717969fa) reduces uniform checkpoint existence to twelve binary conflicts. But at intercept 0, duplicating owners {0,2,30,32} and requesting {60,66,68,−28,−24,−22} fails, whereas deleting any one of those ten marks restores a checkpoint at that intercept. An exact local rule in terms of forbidden subsets needs arity ten. No minimal local obstruction is bigger; fourteen of the 2145 phases have one of size ten, in two shapes. This is not a new globally minimal illegal marking: the ten-mark set already contains globally forbidden pairs.

For each intercept take the downward closure of the complete masks of the allowed shifts; a subset is minimally excluded iff it is outside the closure but all its single deletions are inside. CRT makes the root test exact, and the permutation modulo seven makes it independent of that intercept digit.

```js
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13];
const mod=(x,p)=>(x%p+p)%p;
const V=P.map(p=>new Set(Array.from({length:p},(_,j)=>(j**4+3*j)%p)));
const bit=(s,L,Q)=>L.reduce((m,d,i)=>Q.some(p=>(s+d)%p===0)?m|1<<i:m,0);
const shifts=Array.from({length:15015},(_,s)=>s).filter(s=>bit(s,D,P)===255)
 .map(s=>[s,bit(s,D,P.slice(0,4))|(bit(s,N,P)<<8)]);
const tests=D.map((_,i)=>(1<<i)|(1<<(8+i)))
 .concat(D.slice(0,4).map((_,i)=>(1<<(8+i))|(1<<(12+i))));
const legal=Array.from({length:256},(_,e)=>e).filter(e=>!((e>>4)&e))
 .map(e=>(255^e)|(e<<8));
if(legal.length!==81)throw Error("legal pattern count");

const cache=new Map(),hist={},top=[];
for(let b=0;b<2145;b++){
 const L=[...new Set(shifts.filter(([s])=>P.every((p,i)=>V[i].has(mod(s-b,p)))).map(x=>x[1]))].sort((a,b)=>b-a);
 const M=L.filter((m,i)=>!L.slice(0,i).some(s=>(s&m)===m)),key=M.join();
 if(!cache.has(key)){
  const A=[],good=x=>M.some(s=>(s&x)===x);
  for(let x=1;x<65536;x++)if(!good(x)){
   let ok=true;for(let q=x;q;q&=q-1)if(!good(x^(q&-q))){ok=false;break;}
   if(ok)A.push(x);
  }
  cache.set(key,A);
 }
 for(const x of cache.get(key)){
  const w=x.toString(2).replace(/0/g,"").length;
  hist[w]=(hist[w]??0)+1;if(w===10)top.push([b,x.toString(16)]);
 }
}
if(JSON.stringify(hist)!=='{"2":692,"3":144,"4":1218,"5":432,"6":974,"7":538,"8":312,"9":197,"10":14}'||
 new Set(top.map(z=>z[1])).size!==2||top[0].join()!=="0,ed33"||!top.some(z=>z.join()==="150,b7cc"))throw Error("arity");

```
