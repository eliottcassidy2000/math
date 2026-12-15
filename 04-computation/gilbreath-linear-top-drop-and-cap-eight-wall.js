
function highest(a){let base=0;
 while(a.length>1){let b=1;while(2*b<a.length)b*=2;const r=a.length-b, y=new Uint8Array(r);let non=0;
 for(let i=0;i<r;i++)non|=y[i]=a[i]^a[b+i];
 if(non){a=y;base+=b;}else a=a.subarray(0,b);
 }
 return a[0]===1?base:-1;
}
function zeta(a){const q=Uint8Array.from(a);for(let b=1;b<q.length;b*=2)for(let i=0;i<q.length;i++)if(i&b)q[i]^=q[i^b];return q;}
function runs(a,H){const rs=[],id=new Int32Array(a.length).fill(-1);for(let i=0;i<a.length;){if(a[i]!==0&&a[i]!==H){i++;continue;}let j=i;while(j<a.length&&(a[j]===0||a[j]===H))j++;
 const b=Uint8Array.from(a.slice(i,j),x=>+(x===H)),k=rs.length;id.fill(k,i,j);rs.push({i,j,b});i=j;
}return {rs,id};}
function switchRow(a,H){
 const n=a.length,{rs,id}=runs(a,H);let last=-1;for(const R of rs)last=Math.max(last,highest(R.b));const d=last+1;
 if(!d)return {d,row:a.slice(),first:[],ops:0,pure:0};
 if(d===n){ // empty off-wall sentinel; left trace still needed
 }
 for(const R of rs){R.L=zeta(R.b.subarray(0,d));R.R=zeta(R.b.subarray(Math.max(0,R.b.length-d)).slice().reverse());}
 let active=rs,old=Uint16Array.from(a),cur=new Uint16Array(n),first=[],ops=0;
 function value(i,t){const k=id[i];if(k>=0){const R=rs[k];if(i+t<R.j){
 if(i===R.i)return H*R.L[t];if(i+t===R.j-1)return H*R.R[t];throw Error("non-boundary pure parent");
 }}
 return old[i];
 }
 function trace(t){if(t>=n)return;const v=id[0];first.push(v>=0&&t<rs[v].j?H*rs[v].L[t]:old[0]);}
 trace(0);
 for(let t=1;t<=d;t++){
  active=active.filter(R=>R.j-R.i>t);
  let i=0;
  const process=end=>{for(;i<end;i++){cur[i]=Math.abs(value(i,t-1)-value(i+1,t-1));ops++;}};
  for(const R of active){process(R.i);i=R.j-t;}
  process(n-t);[old,cur]=[cur,old];if(t<d)trace(t);
 }
 const row=new Uint16Array(n-d);let i=0;
 for(const R of active){for(;i<R.i;i++)row[i]=old[i];i=R.j-d;}for(;i<row.length;i++)row[i]=old[i];
 return {d,row:Array.from(row),first,ops,pure:d*n-d*(d+1)/2-ops};
}
function brute(a,H){const rows=[a];while(a.includes(H)){a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));rows.push(a);}return rows;}
function test(){
 let n=0;for(let L=0;L<=7;L++)for(let k=0;k<5**L;k++){
 let q=k;const a=Array.from({length:L},()=>{const b=q%5;q=Math.floor(q/5);return b;});
 const r=switchRow(a,4),b=brute(a,4),last=b.at(-1);
 if(r.d!==b.length-1||r.row.join()!=last.join()||r.first.join()!=b.slice(0,-1).map(x=>x[0]).join())throw [a,r,b];
 n++;}
 return n;
}
function primes(N){let L=Math.ceil(20*N),a=new Uint8Array(L),p=[];
 for(let i=2;i<L;i++)if(!a[i]){p.push(i);if(i*i<L)for(let j=i*i;j<L;j+=i)a[j]=1;if(p.length===N)return p;}throw Error("sieve too short");
}
function fixture(N){
 const p=primes(N);let a=p.slice(1).map((q,i)=>q-p[i]),t=1;
 while(a[0]===1&&a.slice(1).some(v=>v>8)){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));t++;}
 if(a[0]!==1)throw Error("early wall failure");
 const X=a.slice(1).map(x=>x/2);if(X.some(x=>!Number.isInteger(x)))throw Error("parity input");
 const r=switchRow(X,4),chk=brute(X,4);if(r.row.join()!=chk.at(-1).join())throw Error("transition");
 return [N,t,t+r.d,r.first.some(x=>x>=2),r.ops,r.pure,Math.max(...r.row)];
}

// Adapted from the cap-six block clock at math/137b4337052c2529b90f9eba5bb7642e342ab412.
function capSixClock(x){
 const p=zeta(x.map(v=>v&1)),warm=new Uint32Array(x.length+1),y=[];
 for(let i=0;i<x.length;i++)warm[i+1]=warm[i]+(x[i]===1||x[i]===2);
 for(let j=-1,i=0;i<x.length;){if(p[i])j=i;let u=i+1;while(u<x.length&&!p[u])u++;
 const h=zeta(Array.from({length:u-i},(_,a)=>j<0?x[a]>>1:+(warm[a+j+1]===warm[a])));
 for(let k=0;k<h.length;k++)y.push(p[i+k]+2*h[k]);i=u;
 }return y;
}
function verify(N){
 const p=primes(N);let row=p.slice(1).map((q,i)=>q-p[i]),t=1;
 while(row[0]===1&&row.slice(1).some(x=>x>8)){row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));t++;}
 if(row[0]!==1)throw Error("early failure");
 const x=row.slice(1).map(a=>a/2),r=switchRow(x,4),j=r.first.findIndex(x=>x>=2);
 const h=capSixClock(r.row),k=h.findIndex(x=>x>=2);
 return [N,t,t+r.d,r.ops,r.pure,j<0?-1:t+j+1,k<0?-1:t+r.d+k+1];
}

const assert=require("node:assert/strict");assert.equal(test(),97656);const out=[100,1000,10000,100000].map(verify);assert.deepEqual(out,[[100,4,9,439,21,-1,-1],[1000,23,27,3450,444,-1,-1],[10000,54,56,16190,3697,-1,-1],[100000,86,92,550043,49414,-1,-1]]);console.log(out);
