'use strict';
function count(R){
 const n=R.length,M=1<<n,E=new Int32Array(M*n);
 for(let i=0;i<n;i++)E[(1<<i)*n+i]=1;
 let h=0;for(let m=1;m<M;m++)for(let i=0;i<n;i++){const c=E[m*n+i];if(!c)continue;
 if(m===M-1)h+=c;
 for(let f=R[i]&~m;f;f&=f-1){const j=31-Math.clz32(f&-f);E[(m|1<<j)*n+j]+=c;}
 }return h;
}
function board(n,code){const rows=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,code>>=1)if(code&1)rows[i]|=1<<j;else rows[j]|=1<<i;return rows;}

function permutations(a){if(!a.length)return [[]];return a.flatMap((v,i)=>permutations(a.filter((_,j)=>j!==i)).map(p=>[v,...p]));}
function strong(a){for(let i=0;i<a.length;i++){let f=1<<i,old;
 do{old=f;for(let j=0;j<a.length;j++)if(f>>j&1)f|=a[j];}while(f!==old);
 if(f!==(1<<a.length)-1)return false;}return true;}
function enumerate(n){
 const S=permutations(Array.from({length:n-2},(_,i)=>i+2)).flatMap(p=>[[0,1,...p],[1,0,...p]]);
 const e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(i!==0||j!==1)e.push([i,j]);
 const canon=r=>Math.min(...S.map(p=>e.reduce((z,[i,j],k)=>z+((r[p[i]]>>p[j]&1)<<k),0)));
 const collector=new Map;
 for(let c=0;c<(1<<e.length);c++){
  const r=Array(n).fill(0);e.forEach(([i,j],k)=>{if(c>>k&1)r[i]|=1<<j;else r[j]|=1<<i;});
  const h0=count(r);r[0]|=2;const a=count(r);r[0]^=2;r[1]|=1;const b=count(r);r[0]|=2;const h2=a+b-h0;
  for(const [name,h] of [['missing',h0],['double',h2]])if(h===7||h===21){
   let u=r.slice();if(name==='missing'){u[0]^=2;u[1]^=1;}
   if(!strong(u))continue;const key=[name,h,canon(u)].join();
   if(!collector.has(key))collector.set(key,{n,name,h,h0,h2,a:Math.min(a,b),b:Math.max(a,b),rows:u});
  }
 }
 return [...collector.values()];
}

const ok=(x,m)=>{if(!x)throw Error(m);};
const stats={};
for(let n=2;n<=6;n++)for(const t of enumerate(n))(stats[[n,t.name,t.h]]??=[]).push([t.h0,t.a,t.b,t.h2]);
const expected={
 '5,missing,7':5, '6,missing,21':12, '6,double,21':2
};
ok(Object.keys(stats).length===3&&Object.entries(expected).every(([id,num])=>stats[id]?.length===num),'complete fixed-pair census');
ok(stats['6,double,21'].every(x=>x.join()==='15,17,19,21'),'the double aperture rectangle');
const T=[34,13,1,5,15,30],V=[58,13,1,4,14,30],perm=[0,1,5,4,3,2];
ok(perm.every((x,i)=>perm.every((y,j)=>(T[i]>>j&1)===(V[y]>>x&1))),'converse pair');
const C=[2,4,1],S=[16,4,1,7,14];
function join(A,B){
 const ext=((1<<B.length)-1)<<A.length;
 return A.map(v=>v|ext).concat(B.map(v=>v<<A.length));
}
const tc=join(S,C);ok(count(S)===7&&count(C)===3&&count(tc)===21,'triangle lift');
const one=join([16,1,3,7,14],[0]);one[2]^=1<<5;
ok(count(one)===7,'7 at a missing interface');
const m=[8,1,3,6],mt=m.map((_,i)=>m.reduce((s,r,j)=>s+((r>>i&1)<<j),0));
const pair=join(m,mt);pair[1]^=1<<5;
ok(count(pair)===21,'21 at a missing interface, two five-path blocks');
ok(count([6,13,9,1])===7&&count([26,8,11,21,14])===21,'order-minimal unrestricted witnesses');
console.log(JSON.stringify(stats));
