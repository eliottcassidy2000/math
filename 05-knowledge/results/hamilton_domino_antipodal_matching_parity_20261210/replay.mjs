const d=3,K=1<<d;
const trans=Array.from({length:2},()=>new Uint8Array(256));
for(let bit=0;bit<2;bit++){
 let rows=Array(K).fill(0);
 for(let s=0;s<K;s++){
  if(!bit){if(!(s&1))rows[s]=1<<(s>>1);}
  else if(s&1)rows[s]=1<<(s>>1);
  else{
   rows[s]=(1<<(s>>1))^(1<<((s>>1)|(1<<(d-1))));
   if(!(s&2))rows[s]^=1<<((s>>1)|1);
  }
 }
 for(let t=1;t<256;t++){let v=t&-t;trans[bit][t]=trans[bit][t^v]^rows[31-Math.clz32(v)];}
}
let id=0n;for(let j=0;j<K;j++)id|=BigInt(1<<j)<<BigInt(j*K);
const cache=new Map();
function app(M,b){let z=cache.get(M);if(!z){z=[0n,0n];for(let j=0;j<K;j++){let a=Number(M>>BigInt(K*j)&255n);for(let c=0;c<2;c++)z[c]|=BigInt(trans[c][a])<<BigInt(K*j);}cache.set(M,z);}return z[b];}

const bits=x=>x.toString(2).replaceAll("0","").length;
function trace(M){let x=0;for(let i=0;i<K;i++)x^=Number(M>>BigInt(i*(K+1))&1n);return x;}
function ok(h,b){return !(b&&(h&16));}
function counts(q,byBudget){
 const ans=new Map();
 for(let init=0;init<32;init++){
  let D=new Map([[id<<10n|BigInt(init),1n]]);
  for(let i=0;i<q;i++){
   const E=new Map();
   for(const [key,w] of D){
    const s=Number(key&1023n),h=s&31,t=s>>5,M=key>>10n;
    for(let b=0;b<2;b++)if(ok(h,b)){
      const u=(h<<1|b)&31, v=byBudget?t+b:t^b;
      const z=(app(M,b)<<10n)|BigInt(u|(v<<5));E.set(z,(E.get(z)||0n)+w);
    }
   }
   D=E;
  }
  for(const [key,w] of D){const s=Number(key&1023n),h=s&31,t=s>>5;if(h===init&&t%2===0&&trace(key>>10n))ans.set(t,(ans.get(t)||0n)+w);}
 }
 return ans;
}
function physical(q,j){
 const l=(q-1)/2-j;
 let u=1;while(l*u%q!==1)u++;
 const tau=Array.from({length:q},(_,i)=>i),R=new Map();
 function walk(i,prev,first,n){
  if(i===q){
   let x=0,t=0;do{x=(tau[x]+u)%q;t++;}while(x!==0);
   if(t===q)R.set(n,(R.get(n)||0n)+1n);return;
  }
  walk(i+1,0,first,n);
  if(prev||(i===q-1&&first))return;
  const j=(i+1)%q;tau[i]=j;tau[j]=i;
  walk(i+1,1,i===0?1:first,n+1);tau[i]=i;tau[j]=j;
 }
 walk(0,0,0,0);return R;
}
function row(r){return [...r].sort((a,b)=>a[0]-b[0]).map(([i,c])=>[i,String(c)]);}
for(const q of [11,13,17,19,21,23,27,29,31]){
 const r=counts(q,q<=23);
 const expected={11:56,13:170,17:1174,19:3022,21:6679,23:15848,27:94195,29:236583,31:594860};
 if([...r.values()].reduce((a,b)=>a+b,0n)!==BigInt(expected[q]))throw Error('unweighted count');
 if(q<=23&&JSON.stringify(row(r))!==JSON.stringify(row(physical(q,2))))throw Error("physical mismatch at "+q);
 console.log(q,[...r.values()].reduce((a,b)=>a+b,0n).toString(),q===23?row(r):null);
}
