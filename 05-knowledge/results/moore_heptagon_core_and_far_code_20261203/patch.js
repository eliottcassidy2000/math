{

const range=n=>Array.from({length:n},(_,i)=>i), p=7;
const K=Array.from({length:14},()=>new Set());
function link(G,i,j){G[i].add(j);G[j].add(i);}
for(let i=0;i<7;i++){link(K,i,(i+1)%7);link(K,i,i+7);link(K,(i+3)%7,i+7);}
const footprints=[];
for(let i=0;i<14;i++)for(let j=i+1;j<14;j++)if(!K[i].has(j)&&![...K[i]].some(v=>K[j].has(v)))footprints.push([i,j]);
if(footprints.length!==21)throw Error("pairs");
const pools=range(14).map(i=>{
 const t=57-K[i].size-footprints.filter(r=>r.includes(i)).length;
 return Array.from({length:t},()=>{let a=footprints.length;footprints.push([i]);return 14+a;});
});
if(footprints.length!==735||pools.some((a,i)=>a.length!==(i<7?52:50)))throw Error("boundary");
const G=range(3250).map(()=>new Set());
for(let i=0;i<14;i++)for(const j of K[i])link(G,i,j);
footprints.forEach((q,i)=>q.forEach(j=>link(G,14+i,j)));
const mod=x=>(x%p+p)%p;
const plus=(x,y)=>7*mod((x/7|0)+(y/7|0))+mod(x%7+y%7);
const mult=(x,y)=>7*mod((x/7|0)*(y/7|0)-x%7*(y%7))+mod((x/7|0)*(y%7)+(x%7)*(y/7|0));
for(let a=0;a<49;a++)for(let b=0;b<49;b++)for(let i=0;i<14;i++)link(G,749+49*a+b,pools[i][plus(mult(i,a),b)]);
let wedges=0;
for(let i=0;i<G.length;i++){
 const seen=new Set([i,...G[i]]);
 for(const j of G[i])for(const k of G[j])if(k!==i){if(seen.has(k))throw Error([i,k]);seen.add(k);wedges++;}
}
if(G.slice(0,14).some(a=>a.size!==57))throw Error("core");
const choose=x=>x*(x-1)/2;
if(range(8).some(t=>choose(t)+2*choose(7-t)<12))throw Error("separator");
const bound=range(4).map(r=>Math.ceil((12*(100-r)-672)/9));
if(bound.join()!=="59,58,56,55")throw Error("patch");
console.log({edges:G.reduce((s,a)=>s+a.size,0)/2,wedges,bound,maxExtraWithoutErases:Math.floor(21*16/15)});

}
{

const signed=(52n**5n+1454n*7n**5n+1245n*(-8n)**5n-51n*270n+10n)/10n;
if(signed!==36383149n)throw Error('pentagon count offset');
for(let n=10;n<=25;n++){
 function go(S,x,e){if(S.length===5){if(e>7)throw Error('cycle square');return;}
  for(let j=x;j<n;j++)go([...S,j],j+1,e+S.filter(i=>[1,2,n-1,n-2].includes(j-i)).length);
 }go([],0,0);
}
console.log({pentagonResidualCountOffset:String(signed)});

}
