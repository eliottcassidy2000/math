const C=[40,41,42,56,57,58,104,106,120,122,168,170,184,185,186,248,249,250,251,252,253,254,255,504,505,506,507,508,509,510,511];
const T=[[296,312,313],[296,297,312],[296,297,360],[296,297,440],[296,440,441],[424,440,441]];
const B=[43,59,187].flatMap(r=>T.map(t=>[...C,r,...t].sort((a,b)=>a-b)));
const D=Array.from({length:512},(_,x)=>x).filter(x=>(x&40)===40), sub=(a,b)=>(a&b)===a;
const P=[],s=new Uint8Array(110000);
for(let x=2;P.length<8195;x++)if(!s[x]){P.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
if(P[8192]!==84047)throw Error("prime fixture");
const obs=Array(512);
for(const x of D){let v=0;for(let j=0;j<16;j++)v^=((P[8192-512*j-x]-1)>>1)&1;obs[x]=v;}

const W=D.length,idx=new Map(D.map((x,i)=>[x,i]));
const meet=D.map(x=>D.map(y=>idx.get(x&y)));
const banks=new Set(B.map(x=>x.join()));
for(let bi of [5,11,17,0,6,12,1,2,3,4,7,8,9,10,13,14,15,16]){
 const A=B[bi],is=D.map(x=>A.includes(x)), which=new Uint8Array(W),chosen=[];
 const suffix=[...is,0];for(let i=W-1;i>=0;i--)suffix[i]=Number(is[i])+suffix[i+1];
 let nodes=0;
 function dfs(t,d,a){
   nodes++;if(d>5||a>5||d+suffix[t]<5||a+W-t-suffix[t]<5)return;
   if(t===W){
     if(d===5&&a===5){let zz=chosen.map(i=>D[i]);if(!banks.has(zz.join())){let entry=[A,A.filter(x=>!zz.includes(x)),zz.filter(x=>!A.includes(x)),zz];throw Error(JSON.stringify(entry));}}
     return;
   }
   if(is[t]||a<5){
      let p=1,ok=true;
      const r=meet[t];
      for(const k of chosen){let z=r[k];if(!which[z]){ok=false;break;}if(z===k)p^=1;}
      if(ok&&p===obs[D[t]]){chosen.push(t);which[t]=1;dfs(t+1,d,a+Number(!is[t]));which[t]=0;chosen.pop();}
   }
   if(!is[t]||d<5)dfs(t+1,d+Number(is[t]),a);
 }
 dfs(0,0,0);console.log([bi,nodes]);
}

console.log("no exact-five exits from any of the 18 marked banks");
