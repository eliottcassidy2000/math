// Node 18+. Input: the exact pinned instance.rec shown in the companion note.
// Usage: node hodge-eight-plane-denominator-ranks.mjs instance.rec
import { readFileSync } from "node:fs";
import { strict as assert } from "node:assert";
const raw = readFileSync(process.argv[2], "utf8");
assert.match(raw,/^id: eight-plane-configuration$/m);
assert.match(raw,/^A: X0\*\*3\*Y0\*\*3$/m);
const p = 1009, inv=[0,1];
for(let i=2;i<p;i++) inv[i]=p-(Math.floor(p/i)*inv[p%i])%p;
const vars=["X0","X1","X2","Y0","Y1","Y2"];
const cod=a=>a.reduce((x,b,i)=>x+b*16**i,0);
const terms=raw.split("\nF:")[1].split("\nA:")[0].replace(/\s/g,"").replace(/-/g,"+-").split("+").filter(Boolean);
assert.equal(terms.length,236);
const F=terms.map(w=>{
 const [z,t]=w.split("/"), den=+(t??1)%p;
 assert.notEqual(den,0);
 const b=vars.map(x=>{const m=z.match(new RegExp(x+"(?:\\*\\*(\\d+))?"));return m?+(m[1]??1):0});
 assert.equal(b.reduce((a,c)=>a+c,0),6);
 const c=+(z.match(/^-?\d+/)?.[0]??(z.startsWith("-")?-1:1))*inv[den];
 return [b,(c%p+p)%p];
});
const mons=(n,d)=>{
 const a=[];const rec=(L,k)=>{if(L.length===n-1)a.push(cod([...L,k]));else for(let i=0;i<=k;i++)rec([...L,i],k-i);};
 rec([],d);return a.sort((x,y)=>x-y);
};
const rankTest=(der,n,d,a)=>{
 const keys=mons(n,6+d),where=new Map(keys.map((x,i)=>[x,i])),piv=[];
 const add=terms=>{
  const v=new Int32Array(keys.length);let lo=v.length,hi=0;
  for(const [k,c] of terms){const i=where.get(k);assert.notEqual(i,undefined);v[i]=(v[i]+c)%p;lo=Math.min(lo,i);hi=Math.max(hi,i);}
  for(let i=lo;i<=hi;i++){
   const c=v[i];if(!c)continue;
   if(!piv[i]){for(let j=i;j<=hi;j++)v[j]=v[j]*inv[c]%p;piv[i]=[hi,v];return 1;}
   const [last,b]=piv[i];hi=Math.max(hi,last);
   for(let j=i;j<=last;j++)if(b[j])v[j]=(v[j]+p*p-c*b[j])%p;
  }
  return 0;
 };
 let j=0,inc=0;
 for(const g of der)for(const u of mons(n,d+1))j+=add(g.map(([k,c])=>[k+u,c]));
 for(const u of mons(n,d))inc+=add([[u+a,1]]);
 return [j,inc];
};
const J=Array.from({length:6},(_,i)=>F.filter(([b])=>b[i]).map(([b,c])=>[cod(b)-16**i,b[i]*c%p]));
for(const [d,j,m] of [[0,36,1],[2,336,21],[3,756,56],[4,1497,126],[5,2682,246]]){
 const r=rankTest(J,6,d,3+3*16**3); assert.deepEqual(r,[j,m]);console.log("global",d,r);
}
assert.equal(469*469%p,p-1);
for(let mask=0;mask<8;mask++){
 const sign=[0,1,2].map(i=>mask>>i&1?p-469:469);
 const K=Array.from({length:3},(_,j)=>F.filter(([b])=>b[j+3]).map(([b,c])=>{
  const e=[...b]; c=c*e[j+3]%p;e[j+3]--;
  for(let i=0;i<3;i++)for(let z=0;z<e[i+3];z++) c=c*sign[i]%p;
  return [cod([0,1,2].map(i=>e[i]+e[i+3])),c];
 }));
 for(const [d,j,m] of [[0,9,1],[1,18,3],[2,30,6],[3,45,10]]){
  const r=rankTest(K,3,d,6);assert.deepEqual(r,[j,m]);console.log("plane",mask,d,r);
 }
}
