const C=[40,41,42,56,57,58,104,106,120,122,168,170,184,185,186,248,249,250,251,252,253,254,255,504,505,506,507,508,509,510,511];
const T=[[296,312,313],[296,297,312],[296,297,360],[296,297,440],[296,440,441],[424,440,441]];
const B=[43,59,187].flatMap(r=>T.map(t=>[...C,r,...t].sort((a,b)=>a-b)));
const D=Array.from({length:512},(_,x)=>x).filter(x=>(x&40)===40), sub=(a,b)=>(a&b)===a;
const P=[],s=new Uint8Array(110000);
for(let x=2;P.length<8195;x++)if(!s[x]){P.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
if(P[8192]!==84047)throw Error("prime fixture");
const obs=Array(512);
for(const x of D){let v=0;for(let j=0;j<16;j++)v^=((P[8192-512*j-x]-1)>>1)&1;obs[x]=v;}

const banks=new Set(B.map(a=>a.join())), all=[],escapes=[];let eligible=0,qual=0,valid=0;
for(const A of B){
 const S=new Set(A),R=D.filter(x=>!S.has(x)),q=A.map((_,i)=>1n<<BigInt(i)), own=new Map(A.map((x,i)=>[x,i]));
 const wt=Array.from({length:35},()=>[]),  ga=Array.from({length:512},(_,x)=>A.reduce((z,y,i)=>sub(x,y)?z|q[i]:z,0n));
 for(let i=0;i<35;i++)for(let j=i+1;j<35;j++){const k=own.get(A[i]&A[j]);if(k!==i&&k!==j)wt[k].push(q[i]|q[j]);}
 let e0=eligible,v0=valid;
 for(let i=0;i<35;i++)for(let j=i+1;j<35;j++)for(let k=j+1;k<35;k++)for(let l=k+1;l<35;l++){
  const drop=q[i]|q[j]|q[k]|q[l];if([i,j,k,l].some(n=>wt[n].some(w=>(w&drop)===0n)))continue;eligible++;
  const K=A.filter((_,n)=>n!==i&&n!==j&&n!==k&&n!==l),KS=new Set(K),F=new Map(),par=new Map();
  const target=(ga[A[i]]^ga[A[j]]^ga[A[k]]^ga[A[l]])&~drop;
  for(const x of R){
   let req=new Set([x]),p=0,flag=true;
   for(const y of K){if(sub(y,x))p^=1;let z=x&y;if(KS.has(z))continue;if(S.has(z)){flag=false;break;}req.add(z);if(req.size>4){flag=false;break;}}
   if(flag){F.set(x,[...req]);par.set(x,p);}
  }
  for(let changed=true;changed;){changed=false;for(const [x,f] of F)if(f.some(y=>!F.has(y))){F.delete(x);changed=true;}}
  const out=[...F.keys()];if(out.length<4)continue;
  const H=new Map(),pp=[];
  for(let a=0;a<out.length;a++)for(let b=a+1;b<out.length;b++){
   const x=out[a],y=out[b],z=x&y;
   if(!KS.has(z)&&!F.has(z))continue;
   const forced=new Set([...F.get(x),...F.get(y)]);if(!KS.has(z))forced.add(z);if(forced.size>4)continue;
   const p=(ga[x]^ga[y])&~drop,f=[...forced];
   const item=[x,y,f,p];pp.push(item);
   const z0=H.get(p);if(z0)z0.push(item);else H.set(p,[item]);
  }
  for(const [x,y,f,p] of pp)for(const [z,w,g] of H.get(target^p)??[]){
   if(y>=z)continue;
   if(f.some(h=>h!==x&&h!==y&&h!==z&&h!==w)||g.some(h=>h!==x&&h!==y&&h!==z&&h!==w))continue;
   qual++;
   const N=[x,y,z,w],NS=new Set(N);
   if(N.some(x=>{let p=par.get(x);for(const y of N){const z=x&y;if(!KS.has(z)&&!NS.has(z))return true;if(sub(y,x))p^=1;}return p!==obs[x];}))continue;
   valid++;const Z=[...K,...N].sort((a,b)=>a-b);
   if(!banks.has(Z.join()))escapes.push([A,[A[i],A[j],A[k],A[l]],N]);
  }
 }
 all.push([eligible-e0,valid-v0]);
}
console.log({eligible,qual,valid,escapes:escapes.length,example:escapes[0],all});

if(eligible!==39493||qual!==388915||valid!==36||escapes.length)throw Error("unexpected census");
