"use strict";
const assert=(p,m="assertion failed")=>{if(!p) throw Error(m)};
const p=Array.from({length:20},(_,i)=>3**i);
function inverse2(j,h){
  if(!h) return 0;
  const mod=BigInt(p[h]), u=(mod+1n)/2n;
  let r=1n;
  while(j--) r=r*u%mod;
  return Number(r);
}
function merge(a,b,L,desc=false){
  let i=0,j=0,out=[];
  while(out.length<L && (i<a.length || j<b.length)){
    if(j===b.length || (i<a.length && (desc?a[i]>b[j]:a[i]<b[j]))) out.push(a[i++]);
    else out.push(b[j++]);
  }
  return out;
}
function frontier(K,L){
  let old=[], cur=[new Map(),new Map(),new Map([[0,[0]]])];
  let next=Array.from({length:3},()=>new Map());
  const ans=Array.from({length:K+1},()=>[]);
  let states=0;
  for(let i=0;i<L;i++) ans[0].push(i+1);
  function feed(d,h,t,src,odd,j){
    const a=odd?src.map(c=>3*c+2**j):src;
    const r=a[0]%p[h], k=3*h+t;
    d[k]??=new Map();
    const b=d[k].get(r);
    d[k].set(r,b?merge(a,b,L,true):a);
  }
  for(let c=0;c<=K+1;c++){
    for(let k=0;k<cur.length;k++){
      const row=cur[k]; if(!row) continue;
      const h=Math.floor(k/3), t=k%3, j=c-h;
      const mod=p[h], step=2**j, Y=3-t, inv=inverse2(j,h);
      for(const [r,a] of row){
        states++;
        if(c<K+1) feed(next,h,Math.min(t+1,2),a,false,j);
        if(c<K) feed(old,h+1,0,a,true,j);
        if(!c || (c>K && t!==0)) continue;
        const ri = (mod*mod<=Number.MAX_SAFE_INTEGER) ? r*inv%mod : Number(BigInt(r)*BigInt(inv)%BigInt(mod));
        const y=Y+((ri-Y)%mod+mod)%mod;
        const local=[];
        for(let i=0;i<L;i++) {
          const n=(step*y-a[i%a.length])/mod+step*Math.floor(i/a.length);
          assert(n>0 && Number.isSafeInteger(n));
          local.push(n);
        }
        function admit(k){ans[k]=merge(ans[k],local,L);}
        if(c<=K) admit(c);
        if(t===0) admit(c-1);
      }
    }
    cur=next; next=old; old=[];
  }
  return {ans,states};
}
function survives(n,K) {
  for(let i=0;i<K;i++){
    if(n===1) return false;
    n=n%2 ? 3*n+1 : n/2;
    assert(Number.isSafeInteger(n));
  }
  return true;
}
function control(K,L) {
  return Array.from({length:K+1},(_,k)=>{
    const a=[];
    for(let n=1;a.length<L;n++) if(survives(n,k)) a.push(n);
    return a;
  });
}
const high=frontier(36,1), wide=frontier(22,8);
assert(JSON.stringify(high.ans)===JSON.stringify(control(36,1)));
assert(JSON.stringify(wide.ans)===JSON.stringify(control(22,8)));
const r=k=>high.ans[k][0];
assert(r(8)===6 && r(9)===7 && r(12)===7 && r(17)===9 &&
       r(20)===18 && r(23)===25 && r(24)===27 && r(36)===27);
let z=7;
for(let i=0;i<12;i++)z=z%2 ? 3*z+1 : z/2;
assert(z===16 && r(12)===7);
console.log({states:high.states,wideStates:wide.states,firstEightAt22:wide.ans[22]});

