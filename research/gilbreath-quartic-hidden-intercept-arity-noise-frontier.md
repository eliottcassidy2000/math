# Exact arity–noise tradeoff for the hidden quartic intercept

The [sixteen-column certificate](https://github.com/eliottcassidy2000/math/blob/23ad3e35636ffba3b9352f02517c9a43dd8adb36/research/gilbreath-quartic-hidden-intercept-exact-fixed-noisy-query-bank.md) identifies one of 186 local rules, not the hidden intercept itself. It gives a nine-mark clean decoder and the exact unrestricted noisy read count. Here is the sharp tradeoff when each query has at most K marks and no physical mask can be repeated.

    K             ≤8   9   10   11   12   13   14   ≥15
    Max distance   0   1    7   22   42   57   63     64

For every positive distance d at or below its ceiling, the optimum fixed bank size stays exactly 16d. Thus three wrong reports and no erasures cost 112 fixed queries, and ten marks per query are necessary and sufficient. At four wrong reports the bank needs 144 queries and eleven marks per query.

## Six optional marks, not just 64 aliases

A normalized column ignores whether a Boolean test was complemented. In each of the sixteen columns of the clean certificate, the 64 physical masks form an entire Boolean 6-cube: the intersection gives its forced marks and the union minus the intersection gives its six optional marks. Eight columns have eight forced marks and eight have nine. Consequently each column has at least sum of binom(6,j) for 0≤j≤K−9 available masks. Pick d per column. Two rules separate in at least one clean column, so the resulting bank has distance at least d.

For the cap lower bound, the rules at b=90 and b=15 differ only on another full 6-cube with nine forced marks. The number of all queries capable of separating them is exactly that same sum. The sixteen disjoint witness pairs in the source give the bank-size lower bound 16d under every cap. The largest tolerable fault mix follows from d=2t+s+1 for t wrong reports and s known erasures.

The check uses intersections and unions, not just histogram equality: a fiber of 64 distinct masks fitting inside a 6-cube of size 64 is the whole cube. This is about a finite modular observation channel, not consecutive-prime occurrence.

## Replay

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

const tables=[], seen=new Map(), phase=[];
for(let b=0;b<2145;b++){
 const L=[...new Set(shifts.filter(([s])=>P.every((p,i)=>V[i].has(mod(s-b,p)))).map(x=>x[1]))].sort((a,b)=>b-a);
 const M=L.filter((m,i)=>!L.slice(0,i).some(s=>(s&m)===m)), key=M.join();
 if(!seen.has(key)){seen.set(key,tables.length);tables.push(M);}
 phase.push(seen.get(key));
}
const n=tables.length,full=(1n<<BigInt(n))-1n;
if(n!==186)throw Error("class count");
const pc=x=>{let w=0;for(;x;x&=x-1)w++;return w;};

const pairs=[[420,30],[174,84],[1020,240],[321,6],[375,180],[990,180],[285,90],[90,15],[615,30],[420,60],[240,45],[321,66],[390,0],[1092,42],[480,90],[327,147]], bank=[32520,32648,48900,48964,57122,61185,61201,63360,63368,64320,64324,64800,64802,65040,65041,57090];
const f=(b,q)=>tables[phase[b]].some(m=>(m&q)===q);

const sig=q=>{const x=tables.map(A=>+A.some(m=>(m&q)===q));return x.map(y=>y^x[0]).join("");};
const keys=new Map(bank.map((q,i)=>[sig(q),i]));
const clean=tables.map(A=>bank.map(q=>+A.some(m=>(m&q)===q)).join(""));
if(keys.size!==16||new Set(clean).size!==186)throw Error("clean bank");
const C=Array.from({length:16},()=>[]), X=[];
for(let q=0;q<65536;q++){
 const k=keys.get(sig(q));if(k!==undefined)C[k].push(q);
 if(f(90,q)!==f(15,q))X.push(q);
}
const cube=x=>{
 const on=x.reduce((a,b)=>a&b,65535),lib=x.reduce((a,b)=>a|b,0)^on;
 if(x.length!==64||pc(lib)!==6)throw Error("not full cube");
 return pc(on);
};
const w=C.map(cube).sort((a,b)=>a-b);
if(w.join()!=="8,8,8,8,8,8,8,8,9,9,9,9,9,9,9,9" || cube(X)!==9)throw Error("base weights");
```
