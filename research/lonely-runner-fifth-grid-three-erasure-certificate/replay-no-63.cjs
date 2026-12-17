const base=[1,11,15,27,28,29,44,46,51,52,55,57];
const mod=(v,m)=>((v%m)+m)%m;
const canonical=(v,m)=>Math.min(mod(v,m),mod(-v,m));
const inv=(a,m)=>{for(let i=1;i<m;i+=2)if(a*i%m===1)return i;throw Error("inv");};
function safe(V,a,m){return V.every(v=>16*canonical(v*a,m)>=m);}
function seed(){
 const W=[];
 for(let mask=0;mask<4096;mask++){
  const V=base.map((v,i)=>v+128*(mask>>i&1)),H=new Set();
  for(let a=1;a<128;a+=2)if(safe(V,a,256))H.add(canonical(a,32));
  if(H.size===3)W.push([...V,...[...H].map(a=>8*inv(a,32))].map(v=>canonical(v,256)));
 }
 return W;
}
function margin(n){
 const S=seed(), A=Array.from({length:128},(_,i)=>2*i+1), bit=i=>1n<<BigInt(i);
 const M=Array.from({length:512},(_,v)=>A.reduce((a,t,i)=>canonical(v*t,512)>=n?a|bit(i):a,0n));
 const pool=new Set;
 for(const V of S){function f(i,x){if(i===15){pool.add(x);return;}f(i+1,x&M[V[i]]);f(i+1,x&M[V[i]+256]);}f(0,(1n<<128n)-1n);}
 const freq=Array(129).fill(0),pop=v=>{let c=0;for(;v;v&=v-1n)c++;return c;};
 for(const s of pool)freq[pop(s)]++;
 const words=s=>[0,32,64,96].map(k=>Number(s>>BigInt(k)&0xffffffffn)).join(",");
 return {pool:[...pool],min:freq.findIndex(x=>x),freq};
}
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const pts=x=>Array.from({length:128},(_,i)=>i).filter(i=>x>>BigInt(i)&1n).map(i=>2*i+1);

const fs=require("node:fs"),path=require("node:path"),z=require("node:zlib");
const chunks=Array.from({length:6},(_,i)=>fs.readFileSync(path.join(__dirname,"no-63-"+i+".b64"),"utf8").trim());
const [D,C]=JSON.parse(z.gunzipSync(Buffer.from(chunks.join(""),"base64")));
const Q=margin(35).pool;
let F=0n;for(const q of Q)if(pop(q)===4)F|=q;
if(pop(F)!==20||Q.length!==188036||Q.some(q=>pop(q)<4))throw Error("support census");
const valid=new Set(Q.map(q=>(q&~F).toString()+":"+(4-pop(q&F))));
for(const [s,d] of D)if(!valid.has(s+":"+d))throw Error("nonphysical support");
const masks=D.map(([s])=>BigInt(s)), ALL=(1n<<128n)-1n;let leaves=0;
function go(T,Z,O){
 if(T.length===3){const b=1n<<BigInt(T[0]);if(b&(Z|O|F))throw Error("reused bit");go(T[1],Z|b,O);go(T[2],Z,O|b);return;}
 leaves++;
 if(T.length===1){const i=T[0];if(pop(masks[i]&~Z)>=D[i][1])throw Error("bad cardinality leaf");return;}
 const [d,W]=T,den=BigInt(d),U=ALL&~(Z|O|F),load=Array(128).fill(0n);
 if(den<=0n||W.length%2)throw Error("weights");
 let score=0n;
 for(let j=0;j<W.length;j+=2){
  const i=W[j],w=BigInt(W[j+1]),s=masks[i];if(w<=0n)throw Error("weight");
  score+=w*BigInt(D[i][1]-pop(s&O));
  for(let a=s&U;a;a&=a-1n)load[(a&-a).toString(2).length-1]+=w;
 }
 for(const l of load)if(l>den)score-=l-den;
 if(score<=den*BigInt(43-pop(O)))throw Error("non-strict bound");
}
go(C,0n,0n);if(leaves!==1864)throw Error("leaf census");
const B=30604594163035177903110758398223466696n;
if(pop(B)!==64||Q.some(q=>pop(q&B)<4))throw Error("upper witness");
console.log("exact optimum 64");
