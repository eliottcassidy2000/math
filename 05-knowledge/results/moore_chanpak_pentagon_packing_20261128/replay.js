"use strict";
const assert = require("node:assert/strict");
const mod = n => (n%5+5)%5;
const edge = (x,y) => x<y?x+","+y:y+","+x;
const gp=(k)=>{const E=new Set();for(let i=0;i<5;i++){
 E.add(edge(i,mod(i+1))); E.add(edge(5+i,5+mod(i+k))); E.add(edge(i,5+i));}
 return E;};
const hs=()=>{const E=new Set(),p=(i,x)=>5*i+mod(x),q=(j,y)=>25+5*j+mod(y);
 for(let i=0;i<5;i++)for(let x=0;x<5;x++){
 E.add(edge(p(i,x),p(i,x+1)));E.add(edge(q(i,x),q(i,x+2)));
 for(let j=0;j<5;j++) E.add(edge(p(i,x),q(j,x+i*j)));}
 return E;};
function inspect(n,d,E){
 const adj=Array.from({length:n},(_,u)=>Array.from({length:n},(_,v)=>v).filter(v=>E.has(edge(u,v))));
 const list=[];
 function walk(P){let u=P.at(-1),a=P[0];if(P.length===5){if(P[1]<u && E.has(edge(a,u))) list.push(P);return;}
 for(const v of adj[u])if(v>a&&!P.includes(v))walk(P.concat(v));}
 for(let a=0;a<n;a++)walk([a]);
 let r=d*(d-1)**2/2,c=n*r/5;
 assert.equal(list.length,c);
 const gram=Array.from({length:n},()=>Array(n).fill(0));
 for(const C of list)for(const u of C)for(const v of C)gram[u][v]++;
 for(let u=0;u<n;u++)for(let v=0;v<n;v++)
 assert.equal(gram[u][v],u===v?r:E.has(edge(u,v))?(d-1)**2:d-1);
 const bits=list.map(C=>C.reduce((s,v)=>s|(1n<<BigInt(v)),0n));
 const expected=[c-5*r+4+5*d*(d-2),5*(r-1)-10*(d-2)**2-15*(d-2),5*(d-2)**2,5*(d-2),0];
 const pc=new Uint8Array(65536); for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
 const pop=z=>{let s=0;while(z){s+=pc[Number(z&65535n)];z>>=16n;}return s;};
 for(let i=0;i<c;i++){const h=[0,0,0,0,0];
 for(let j=0;j<c;j++)if(i!==j)h[pop(bits[i]&bits[j])]++;
 assert.deepEqual(h,expected);}
 const neighbor=bits.map(x=>bits.reduce((s,y,j)=>x&y?s:s|(1n<<BigInt(j)),0n));
 const common=Array.from({length:4},()=>new Set());
 let triples=0;
 for(let i=0;i<c;i++)for(let j=i+1;j<c;j++){
  const type=pop(bits[i]&bits[j]),cnt=pop(neighbor[i]&neighbor[j]);
  common[type].add(cnt);
  if(type===0)triples+=cnt;
 }
 const rows=common.map(S=>[...S].sort((a,b)=>a-b));
 assert.equal(triples%3,0);
 if(d===7){assert.deepEqual(rows,[[458,486,500,528],[532,546],[602,616],[672]]);
 assert.equal(triples/3,83763120);}
 console.log({d,pentagons:c,intersection:expected,disjointPairs:c*expected[0]/2,commonDisjoint:rows,disjointTriples:triples/3});
}
const e5=new Set(Array.from({length:5},(_,i)=>edge(i,mod(i+1))));
inspect(5,2,e5);inspect(10,3,gp(2));inspect(50,7,hs());
const chords=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if(!e5.has(edge(i,j)))chords.push([i,j]);
const hist={};
for(let mask=0;mask<(1<<chords.length);mask++){
 const A=new Set(Array.from({length:5},(_,i)=>i+","+mod(i+1)));
 chords.forEach(([u,v],i)=>A.add((mask>>i)&1?u+","+v:v+","+u));
 let h=0;function walk(P){if(P.length===5){h++;return;}
 for(let v=0;v<5;v++)if(!P.includes(v)&&A.has(P.at(-1)+","+v))walk(P.concat(v));}
 for(let u=0;u<5;u++)walk([u]);hist[h]=(hist[h]||0)+1;
}
assert.deepEqual(hist,{9:10,11:5,13:10,15:7});
console.log(hist);
