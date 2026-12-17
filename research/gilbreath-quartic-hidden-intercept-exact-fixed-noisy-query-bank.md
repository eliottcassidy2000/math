# Hidden quartic intercept: sixteen fixed marking queries, with exact fault costs

In the [hidden-intercept problem](https://github.com/eliottcassidy2000/math/blob/9dcf1bb7dad9dfb80c882b7f53d215f3ba425a00/research/gilbreath-quartic-hidden-intercept-local-rule-eight-query-decoder.md), the unknown is one of 186 local compatibility rules. A query names a subset of the 16 marks and asks if there is a checkpoint for those marks at the hidden intercept. The direction matters: this is not recovery of a hidden marking by reading known intercepts.

**Exactly sixteen fixed queries are necessary and sufficient.** This is twice the adaptive optimum. Queries with at most nine marks suffice in the noiseless case, but no bank capped at nine marks tolerates even one erasure without rereading a mask.

More generally, with t wrong answers and s located erasures, let d=2t+s+1. When distinct *physical marking masks* are allowed, the exact fixed budget is **16d for d≤64**. For d≥65 even the entire cube of marking masks is insufficient. For example, one wrong answer needs 48 fixed queries. Distinct masks may induce identical or complementary Boolean tests; these are still separate opportunities to query.

## Witness pairs and upper bank

The following sixteen pairs of full-rule representatives use intercepts modulo 2145:
```
420,30  174,84  1020,240  321,6  375,180  990,180  285,90  90,15  615,30  420,60  240,45  321,66  390,0  1092,42  480,90  327,147
```
Every pair must be distinguished, but no query on the entire 16-bit cube distinguishes two of the listed pairs. Their sets of distinguishing physical masks are nonempty and disjoint. Their sizes in the given order are 64, 256, 64, 256, 96, 96, 64, 64, 64, 64, 64, 256, 80, 384, 64, 256. Thus any fixed query bank with pairwise answer distance at least d must use at least 16d masks. A pair with only 64 distinguishing masks shows impossibility above 64. With the arity cap nine, two of the listed pairs have only one distinguishing mask, ruling out even a single erasure.

The matching clean bank, in decimal masks with owner bits below request bits, is
```
32520, 32648, 48900, 48964, 57122, 61185, 61201, 63360, 63368, 64320, 64324, 64800, 64802, 65040, 65041, 57090.
```
Its 186 answer strings are distinct and each mask has at most nine marked positions. Each of the sixteen column partitions has 64 physical realizations, counting both orientations of the same yes/no partition. The partitions are distinct. For fault distance d, take d realizations of each, inverting predetermined complemented answers. A pair separated in at least one original column is then separated in at least d physical answers. The standard adversarial criterion is distance >2t+s: after deleting known erasures, the radius-t Hamming balls around different answers are disjoint exactly under this condition.

This is a finite inverse problem for local wheel rules. It makes no claim about arithmetic prime occurrence.

## Exact replay

The first pass builds the local tables by the reduced CRT image test. The second verifies the sixteen pair witnesses by trying every physical mask, and counts physical realizations of each bank column.
```js
const base=()=>{const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13];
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
const witnesses=Array(16).fill(0);let overlap=0;const short=Array(16).fill(0);
for(let q=0;q<65536;q++){
 let found=-1;
 for(let i=0;i<pairs.length;i++){const [u,v]=pairs[i];if(f(u,q)===f(v,q))continue;if(found>=0)overlap++;found=i;witnesses[i]++;short[i]+=pc(q)<=9;}
}
if(overlap||witnesses.some(x=>!x))throw Error('disjoint-pair lower bound');
if(bank.length!==16||bank.some(q=>pc(q)>9)||
 new Set(tables.map(M=>bank.map(q=>+M.some(m=>(m&q)===q)).join(""))).size!==186)
 throw Error('upper bound');
return {witnesses,short};

};
const checkColumns=()=>{const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13];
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

const bank=[32520,32648,48900,48964,57122,61185,61201,63360,63368,64320,64324,64800,64802,65040,65041,57090];

const weight=a=>a.toString(2).replace(/0/g,"").length;
const sig=q=>{const z=tables.map(M=>+M.some(m=>(m&q)===q));return z.map(x=>x^z[0]).join("");};
const keys=bank.map(sig), by=Array.from({length:16},()=>Array(17).fill(0));
const index=new Map(keys.map((s,i)=>[s,i]));
for(let q=0;q<65536;q++){const i=index.get(sig(q));if(i!==undefined)by[i][weight(q)]++;}
return by;

};
const r=base(), columns=checkColumns();
if(r.witnesses.join()!=="64,256,64,256,96,96,64,64,64,64,64,256,80,384,64,256" ||
   r.short.join()!=="7,37,7,37,13,2,7,1,7,1,7,37,8,66,7,37" ||
   columns.some(c=>c.reduce((x,y)=>x+y,0)!==64) ||
   columns.map(c=>c.slice(0,10).reduce((x,y)=>x+y,0)).join()
     !=="7,1,7,1,1,7,1,7,1,7,1,7,1,7,1,7")throw Error("final census");
```
