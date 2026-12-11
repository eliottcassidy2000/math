// Run: node --max-old-space-size=4096 FILE
const text=console.log;
const cycle=(R,N)=>{let p=R;for(let k=1;k<=N;k++){
 if(p.some((row,i)=>row>>i&1))return k;
 p=mul(p,R,N);
}return 0;};
function mul(A,B,N){return A.map(a=>{let b=0;while(a){const v=a&-a;a^=v;b|=B[31-Math.clz32(v)];}return b;});}
function rows(k,t){const N=1<<(k-1),R=Array(N).fill(0);
 for(let x=0;x<N;x++)for(let y=0;y<N;y++){
 const v=j=>j===0?(t===2?1:0):x>>(j-1)&1,z=j=>y>>(j-1)&1;
 if((v(0)|v(1))!==Number(t!==0))continue;
 let f=true;for(let j=1;j<=k-2;j++)if((v(j-1)^z(j))!==(v(j)|v(j+1)))f=false;
 if(v(k-1)>(v(k-2)^z(k-1)))f=false;
 if(f)R[x]|=1<<y;
 }return R;}
const k=6,N=32;
const rs=[0,1,2].map(t=>rows(k,t));
const encode=R=>String.fromCharCode(...R.flatMap(r=>[r&65535,r>>>16]));
const start=encode(Array.from({length:N},(_,i)=>1<<i)),Q=[start],seen=new Set(Q);
const tab=rs.map(R=>[0,16].map(s=>{const a=new Int32Array(65536);for(let j=1;j<a.length;j++){const v=j&-j;a[j]=a[j^v]|R[s+31-Math.clz32(v)];}return a;}));
const buf=new Uint16Array(64),R=new Int32Array(32);
function hasCycle(){let A=-1;for(;;){let B=0;for(let i=0;i<32;i++)if((A>>>i&1)&&(R[i]&A))B|=1<<i;if(!B)return false;if(A===B)return true;A=B;}}
let loop=0,cyclic=0;
for(let j=0;j<Q.length;j++){
 const w=Q[j];let diag=false;
 for(let i=0;i<32;i++){const x=w.charCodeAt(2*i)|(w.charCodeAt(2*i+1)<<16);R[i]=x;if(x>>>i&1)diag=true;}
 if(diag)loop++;else if(hasCycle())cyclic++;
 for(const [lo,hi] of tab){
   for(let i=0;i<64;i+=2){const x=lo[w.charCodeAt(i)]|hi[w.charCodeAt(i+1)];buf[i]=x&65535;buf[i+1]=x>>>16;}
   const s=String.fromCharCode(...buf);if(!seen.has(s)){seen.add(s);Q.push(s);}
 }
 if(j%1000000===0)text({j,total:Q.length,cyclic});
}
if(Q.length!==4393242||loop!==3727593||cyclic!==0)throw Error('closure mismatch');
text({n:Q.length,loop,cyclic});
{
let c=0;
for(let n=1;n<=8;n++){
 const all=Array.from({length:3**n},(_,j)=>j.toString(3).padStart(n,'0'));
 const forward=s=>Array.from(s,(t,i)=>{const S=Number(t==='2'),next=Number(s[(i+1)%n]==='2'),R=Number(t!=='0')^next;return R?2:S;}).join('');
 let I=new Set(all);
 for(let k=2;k<=6;k++){
  I=new Set([...I].map(forward));
  const N=1<<(k-1),rs=[0,1,2].map(t=>rows(k,t));
  const id=Array.from({length:N},(_,i)=>1<<i);
  for(const w of all){let R=id;for(const t of w)R=mul(R,rs[Number(t)],N);
   if(I.has(w)!==R.some((r,i)=>r>>>i&1))throw Error([n,k,w]);c++;
  }
 }
}
text(c);
}
