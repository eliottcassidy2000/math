'use strict';
const assert=require('node:assert/strict');
const parity=x=>{x^=x>>>16;x^=x>>>8;x^=x>>>4;return (0x6996>>>(x&15))&1;};
function mul(a,b,n){
 if(n===1)return a&b;
 const t=n>>1, mask=(1<<t)-1, a0=a&mask,b0=b&mask,a1=a>>t,b1=b>>t;
 const w=mul(a1,b1,t);
 return (mul(a0,b0,t)^mul(w,1<<(t-1),t)) | ((mul(a0,b1,t)^mul(a1,b0,t)^w)<<t);
}
function run(n,active=Array.from({length:n},(_,i)=>i+1),full=true){
 const N=1<<n,F=N-1;
 const left=x=>(x<<1&F)|(x>>>(n-1));
 const right=x=>(x>>>1)|((x&1)<<(n-1));
 const R=x=>left(x)^(x|right(x));
 const lo=x=>31-Math.clz32(x&-x);
 const cols=[], ct=[], fw=[], tr=[];
 for(let r=1;r<=n;r++){
  cols[r]=Array.from({length:n},(_,j)=>mul(r,1<<j,n));
  ct[r]=Array.from({length:n},(_,j)=>cols[r].reduce((v,c,k)=>v|(((c>>j)&1)<<k),0));
  fw[r]=new Uint32Array(N);tr[r]=new Uint32Array(N);
  for(let x=1;x<N;x++){
   fw[r][x]=fw[r][x&(x-1)]^cols[r][lo(x)];
   tr[r][x]=tr[r][x&(x-1)]^ct[r][lo(x)];
  }
 }
 const rad=Array(N);
 for(let b=0;b<N;b++){
   let list=[];
   if(b===F)list=[F/3,2*F/3];
   else for(let start=0;start<n;start++) if(!(b>>((start+n-1)%n)&1)){
     let j=start,k=1,z=1<<j;
     while(b>>j&1){j=(j+1)%n;k++;if(k%2)z|=1<<j;}
     if(k%2)list.push(z);
   }
   rad[b]=list;
 }
 const ans=[];
 for(let b=0;b<N;b++){
   const p=new Uint32Array(n), v=new Uint8Array(n);let power=0,bad=false;
   for(const r of active){ if(bad)break;
     const br=tr[r][b], L=left(br)^br^right(br);
     power+=(n-rad[br].length)/2;
     for(const z of rad[br]){
       let x=fw[r][z],rhs=parity(L&z);
       while(x){
         const j=31-Math.clz32(x);
         if(p[j]){x^=p[j];rhs^=v[j];}
         else{p[j]=x;v[j]=rhs;rhs=0;break;}
       }
       if(rhs){bad=true;break;}
     }
   }
   if(bad)continue;
   if(!full){ans.push(b);continue;}
   function go(i,a){
    if(i===n){
      let sign=1;
      for(const r of active){
        const ar=tr[r][a],br=tr[r][b];
        let sum=0;
        for(let x=0;x<N;x++)sum+=1-2*parity((ar&x)^(br&R(x)));
        assert.equal(Math.abs(sum),2**((n+rad[br].length)/2));
        if(sum<0)sign=-sign;
      }
      ans.push([a.toString(16),b.toString(16),sign,power]);return;
    }
    if(!p[i]){go(i+1,a);go(i+1,a|(1<<i));}
    else go(i+1,a|((parity(a&p[i])^v[i])<<i));
   }
   go(0,0);
 }
 return ans;
}


for(const n of [4,8,16]){
 const modes=run(n); assert.equal(modes.length,({4:24,8:5,16:1})[n]);
 if(n===8)assert.deepEqual(modes,[["0","0",1,0],["ff","55",1,25],["ad","6b",-1,23],["da","b6",-1,23],["99","bb",1,26]]);
 console.log(n,modes);
}
const prefixes=[5,6,7,8,9].map(j=>run(16,Array.from({length:j},(_,i)=>i+1),false));
assert.deepEqual(prefixes.map(a=>a.length),[2531,435,18,5,1]);
assert.deepEqual(prefixes[4],[0]);
