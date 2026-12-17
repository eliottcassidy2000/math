# Exact growth at the sharp infinite cap-five deficit

For the [sharp ten-unit infinite return](https://github.com/eliottcassidy2000/abstract-structures/blob/544651da5f1b876280c41a357c575905136fe0a9/research/gilbreath-cap-five-sharp-ten-unit-infinite-return.md), the entire family is larger than the exhibited periodic tape. At length 100 there are 112 marked prefixes of deficit at most ten on the 7# wheel, all with the same edge: 1 at fold 0, 4 at fold 1, zero at folds 28 and 29, and 3 elsewhere. Precisely 64 prefixes are indefinitely extendable, partitioned 16,16,32 by starting residues 52,58,61.

Since the entire budget is already spent, the future edge must remain 3. Divisibility forces the second-fold row to be 3 times a binary row, and Pascal inversion gives its bit at i as [i=0] XOR [(i&27)=26]. This uniquely determines the first differences of the gap word: start at difference 4 and toggle 1↔4 on each nonzero binary bit. After the initial bit, this is 64-periodic (the indicator itself is 32-periodic and has an even number of toggles per 64). The individual gaps need not be periodic. At 64-gap boundaries, retain only the last gap and unit residue.

Encode (residue,gap) by 5*residue+gap−1. From the length-100 frontier, delete states that cannot move by 64 gaps to any surviving state, repeating until stable. Four states survive: {337,357} and {370,372}. In each component every ordered state pair, including a loop, has exactly four distinct 64-gap paths, and there are no cross-component transitions. Therefore the number of indefinitely extendable marked prefixes is exactly **64·8^k** at length 100+64k. Entropy per gap is log(8)/64. This is a wheel-admissible finite-state family, not a consecutive-prime realization.

```js

function run(P,B) {
 const good=new Uint8Array(P);for(let x=0;x<P;x++)good[x]=[3,5,7,11,13,17,19,23].every(p=>P%p||x%p);
 const out=Array.from({length:B+1},()=>({n:0,ret:0}));const word=[],D=[new Uint8Array(1000)];
 let start,visits=0;const frontier=[];
 const record=(def,n,ret)=>{
  const o=out[def];if(n>o.n){o.n=n;o.w=word.slice(0,n).join('');o.x=start;}
  if(ret&&n>o.ret){o.ret=n;o.rw=word.slice(0,n).join('');o.rx=start;}
 };
 function walk(x,n,def,drop,ret){
  if(n===100){frontier.push([start,def,word.slice(0,n).join('')]);return;} if(n>999 || ++visits>1e8)throw Error('size limit');
  const a=D[n],b=D[n+1]??(D[n+1]=new Uint8Array(1000));
  for(let j=1;j<=5;j++){
   const z=(x+j)%P;if(!good[z])continue;
   b[0]=j;
   for(let k=1;k<=n;k++)b[k]=Math.abs(a[k-1]-b[k-1]);
   const e=b[n],loss=n===0?5-e:n===1?4-e:3-e,d=def+loss;
   if(d>B)continue;
   if(loss<0)throw Error('bound');
   word[n]=j;const R=ret||(n>=2&&drop&&e===3);
   record(d,n+1,R);walk(z,n+1,d,drop||n>=2&&e<3,R);
  }
 }
 for(start=0;start<P;start++)if(good[start])walk(start,0,0,false,false);
 for(let j=1;j<=B;j++){
  if(out[j-1].n>out[j].n){let {n,w,x}=out[j-1];Object.assign(out[j],{n,w,x});}
  if(out[j-1].ret>out[j].ret){let {ret,rw,rx}=out[j-1];Object.assign(out[j],{ret,rw,rx});}
 }
 return {P,visits,out,frontier};
}


const P=105,F=run(P,10).frontier,ok=x=>x%3&&x%5&&x%7;
if(F.length!==112)throw Error('frontier');
for(let [x,n,w] of F){
 let a=[...w].map(Number), b=[];
 while(a.length){b.push(a[0]);a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));}
 if(n!==10||b.some((v,i)=>v!==(i===0?1:i===1?4:i===28||i===29?0:3)))throw Error('edge');
}
let d=[4];for(let i=0;i<300;i++)d.push(((i===0?1:0)^((i&27)===26?1:0))?5-d.at(-1):d.at(-1));
const init=F.map(([x,_,w])=>[x,[...w].reduce((a,b)=>a+Number(b),x)%105,Number(w.at(-1))]);
const id=(x,g)=>5*x+g-1,marks=[...new Set(init.map(([_,x,g])=>id(x,g)))];
function step(v,i){const x=Math.floor(v/5),g=v%5+1;
 return [g-d[i],g+d[i]].filter(a=>a>=1&&a<=5&&ok((x+a)%P)).map(a=>id((x+a)%P,a));
}
const edges=new Map(),seen=new Set(marks),queue=marks.slice();
while(queue.length){
 const v=queue.pop();let L=new Map([[v,1]]);
 for(let i=99;i<163;i++){const K=new Map();
  for(const [u,c] of L)for(const z of step(u,i))K.set(z,(K.get(z)??0)+c);
  L=K;
 }
 edges.set(v,L);
 for(const z of L.keys())if(!seen.has(z)){seen.add(z);queue.push(z);}
}
let live=new Set(seen),old;
do{old=live.size;live=new Set([...live].filter(v=>[...edges.get(v).keys()].some(w=>live.has(w))));}while(old!==live.size);
if(String([...live].sort((a,b)=>a-b))!=='337,357,370,372')throw Error('live');
for(const C of [[337,357],[370,372]])for(const v of C)for(const w of live)
 if((edges.get(v).get(w)??0)!==(C.includes(w)?4:0))throw Error('multiplicity');
if(String([52,58,61].map(x=>init.filter(([a,b,c])=>x===a&&live.has(id(b,c))).length))!=='16,16,32')
 throw Error('multiplicity at frontier');

```
