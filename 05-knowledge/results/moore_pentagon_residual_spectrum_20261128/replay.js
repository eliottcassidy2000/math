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
 const S1=Array(c).fill(0),S2=S1.slice(),freq=Array.from({length:c},()=>Array(6).fill(0));
 const K=2*expected[0]-c+25*(d-3),L=d*d-7*d+14,q=d-2;
 for(let i=0;i<c;i++)for(let j=i+1;j<c;j++){
  const type=pop(bits[i]&bits[j]),cnt=pop(neighbor[i]&neighbor[j]);
  common[type].add(cnt);
  if(type===0){
   let m=0;for(const u of list[i]) for(const v of list[j]) m+=E.has(edge(u,v));
   assert.equal(cnt,K+L*m);
   for(const x of [i,j]){S1[x]+=m; S2[x]+=m*(m-1)/2;freq[x][m]++;}
   triples+=cnt;
  }
 }
 for(let i=0;i<c;i++){
  assert.equal(S1[i],5*q*(r-d*d+4));assert.equal(S2[i],15*q**3-10*q*q+5*q);
  if(d===7)assert.deepEqual(freq[i],[4,0,400,400,0,5]);
  const C=list[i], groups=C.map(u=>adj[u].filter(x=>!C.includes(x)));
  const A=groups.flat(),Y=adj.map((_,i)=>i).filter(y=>!C.includes(y)&&!A.includes(y));
  assert.equal(Y.length,q*(q-1));
  const rows=Y.map(y=>groups.map(P=>{
    const a=P.filter(x=>E.has(edge(x,y)));assert.equal(a.length,1);return a[0];}));
  for(let a=0;a<5;a++)for(let b=a+1;b<5;b++){
   const pairs=new Set(rows.map(z=>z[a]+","+z[b]));assert.equal(pairs.size,Y.length);
   for(const x of groups[a])for(const y of groups[b]){
    const forbidden=E.has(edge(x,y))||adj[x].some(z=>A.includes(z)&&E.has(edge(y,z)));
    assert.equal(pairs.has(x+","+y),!forbidden);
   }
  }
  for(let a=0;a<Y.length;a++){
   const ys=adj[Y[a]].filter(v=>Y.includes(v));assert.equal(ys.length,q-3);
   for(let j=0;j<5;j++){
    const allowed=groups[j].filter(x=>!rows[a].some(z=>x===z||E.has(edge(x,z))));
    const reached=ys.map(v=>rows[Y.indexOf(v)][j]);
    assert.deepEqual(reached.sort((a,b)=>a-b),allowed.sort((a,b)=>a-b));
   }
  }
 }
 const rows=common.map(S=>[...S].sort((a,b)=>a-b));
 assert.equal(triples%3,0);
 if(d===7){assert.deepEqual(rows,[[458,486,500,528],[532,546],[602,616],[672]]);
 assert.equal(triples/3,83763120);}
 console.log({d,pentagons:c,intersection:expected,disjointPairs:c*expected[0]/2,commonDisjoint:rows,disjointTriples:triples/3});
}
const e5=new Set(Array.from({length:5},(_,i)=>edge(i,mod(i+1))));
inspect(5,2,e5);inspect(10,3,gp(2));inspect(50,7,hs());

const d=57n,q=d-2n,r=d*(d-1n)**2n/2n,c=(d*d+1n)*r/5n;
const b=c-5n*r+4n+5n*d*q,K=2n*b-c+25n*(d-3n),L=d*d-7n*d+14n;
const s1=5n*q*(r-d*d+4n),s2=15n*q**3n-10n*q*q+5n*q;
const total=c*(b*K+L*s1)/6n;
assert.equal(total,31955074254191693404800n);
assert.equal(s1-2n*s2,18754725n);
console.log({conditionalTriplePacking:String(total),singleEdgeLowerBound:String(s1-2n*s2)});

const p0=(52n**5n+1454n*7n**5n-1245n*8n**5n-51n*270n+10n)/10n;
assert.equal(p0,36383149n);
for(let f=0n;f<=55n;f++)for(const a4 of [0n,(59675n-5n*f)/3n]){
 const P=[p0-f,18933750n-a4,2286625n+3n*a4+5n*f,59675n-3n*a4-5n*f,a4,f];
 assert.equal(P.reduce((x,y)=>x+y,0n),b);
 assert.equal(P.reduce((x,y,i)=>x+y*BigInt(i),0n),s1);
 assert.equal(P.reduce((x,y,i)=>x+y*BigInt(i*(i-1)/2),0n),s2);
 assert.equal(P.every(x=>x>=0n),true);
 assert.equal(P[1]>=18913859n,true);
}
