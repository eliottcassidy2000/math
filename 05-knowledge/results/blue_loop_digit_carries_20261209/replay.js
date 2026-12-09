
const mod=(a,n)=>(a%n+n)%n;
function terraces(k, visit){
 const r=[0], cnt=Array.from({length:1+(k>>1)},(_,d)=>2*d===k?1:2);
 function rec(bits){
   if(r.length===k){visit(r);return}
   const a=r.at(-1);
   for(let b=1;b<k;b++)if(!(bits>>b&1)){
     const d=Math.min(mod(b-a,k),mod(a-b,k)); if(!cnt[d])continue;
     cnt[d]--;r.push(b);rec(bits|1<<b);r.pop();cnt[d]++;
   }
 }
 rec(1);
}
function signed(k,r,visit){
 const avail=(1<<k)-2, x=[0];
 function rec(bits){
   let j=x.length; if(j===k){visit(x);return}
   let h=mod(r[j]-r[j-1],k);
   for(let d of new Set([h,k-h]))if(bits>>d&1){
     if(d===h)x.push(mod(x.at(-1)+d,2*k));
     else x.push(mod(x.at(-1)-d,2*k));
     rec(bits^(1<<d));x.pop();
     if(2*d===k){x.push(mod(x.at(-1)-d,2*k));rec(bits^(1<<d));x.pop()}
   }
 }
 rec(avail);
}
function board(k,x) {
 let n=2*k, y=[...x,...x.slice().reverse().map(a=>(a+k)%n)], root=[], val=[];
 for(let i=0;i<k;i++){
   let d=mod(y[i+1]-y[i],n);
   if(d<=k){root[d]=y[i];val[d]=1}
   else {root[n-d]=y[i+1];val[n-d]=0}
 }
 return y.map((a,i)=>y.reduce((s,b,j)=>{
   if(i===j)return s; let d=mod(b-a,n);
   let z=d<=k?val[d]^(mod(a-root[d],n)>=k):1^val[n-d]^(mod(b-root[n-d],n)>=k);
   return s|(z<<j)
 },0))
}
function hamilton(A){
 const n=A.length, full=(1<<n)-1, dp=new Float64Array((1<<n)*n);
 for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
 for(let s=1;s<full;s++)for(let bits=s;bits;bits&=bits-1){
   const i=31-Math.clz32(bits&-bits), v=dp[s*n+i];if(!v)continue;
   for(let z=A[i]&~s;z;z&=z-1){let u=z&-z,j=31-Math.clz32(u);dp[(s|u)*n+j]+=v}
 }
 return dp.subarray(full*n).reduce((a,b)=>a+b,0);
}
function counts(k){
 let T=0, U=0, negrev=0,rev=0, end={}, words=new Set(), hs=new Map(), unique=0, first=0,max=0, triMax=0;
 terraces(k,r=>{
   T++;let a=r.at(-1);end[a]=(end[a]||0)+1;
   if(r.every((x,i)=>mod(r[k-1-i]+x-a,k)===0))negrev++;
   if(r.every((x,i)=>mod(r[k-1-i]-x-a,k)===0))rev++;
   signed(k,r,x=>{
     let b=board(k,x); const key=b.join(',');
     if(words.has(key))return;words.add(key);
     if(k<=7){let h=hamilton(b);hs.set(h,(hs.get(h)||0)+1)}
     const pop=s=>{let c=0;while(s){s&=s-1;c++}return c};
     if(!b.every(s=>pop(s)===k||pop(s)===k-1))throw "degrees";
   });
 });
 return {k,T,rev,negrev,end,L:words.size/2, numberH:hs.size, H:k<=6?[...hs.entries()].sort((a,b)=>a[0]-b[0]).map(([h,c])=>[h,c/2]):k===7?{min:Math.min(...hs.keys()),max:Math.max(...hs.keys()),head:[...hs.entries()].sort((a,b)=>a[0]-b[0]).slice(0,12)}:null};
}

function check(ok,msg){if(!ok)throw new Error(msg)}
const gcd=(x,y)=>y?gcd(y,x%y):x;
function isTerrace(k,z){
 if(z.length!==k||z[0]!==0||new Set(z).size!==k)return false;
 const seen=Array(1+(k>>1)).fill(0);
 for(let i=1;i<z.length;i++){let d=mod(z[i]-z[i-1],k);seen[Math.min(d,k-d)]++}
 return seen.slice(1).every((c,i)=>c===(2*(i+1)===k?1:2));
}
function stack(a,b,x,y,c,t){
 let z=[];
 for(let i=0;i<a;i++)for(let j=0;j<b;j++){
   let u=i%2?b-1-j:j;
   z.push(y[u]+b*mod(c[u]*x[i]+t[u],a))
 }
 return z
}
function verifyCuts(k,r){
 const d=Math.min(r.at(-1),k-r.at(-1)), words=new Set();let z=r.slice();
 for(let j=0;j<=(2*d===k?1:2);j++){
   check(isTerrace(k,z),"cut does not give terrace");
   words.add(z.join(","));
   for(let i=0;i<k-1;i++){
     let w=mod(z[i+1]-z[i],k);if(Math.min(w,k-w)!==d)continue;
     const next=[...z.slice(i+1),...z.slice(0,i+1)].map(v=>mod(v-z[i+1],k));
     z=next;break;
   }
 }
 check(k<4||words.size===(2*d===k?2:3),"cut not free");
 check(z.join(",")===r.join(","),"cut orbit didn't close");
}
function intersectingPairsParity(A){
 const n=A.length,map=Array.from({length:n},(_,i)=>n-1-i),mask=(p)=>p.reduce((a,x)=>a|1<<x,0);let parity=0;
 for(let start=0;start<n-2;start++){
   const path=[start];
   function go(v,seen){
     if(path.length>=3&&(path.length&1)&&(A[v]>>start&1)){
       let rev=path.slice().reverse().map(i=>map[i]),mi=rev.indexOf(Math.min(...rev));
       rev=[...rev.slice(mi),...rev.slice(0,mi)];
       if(seen&mask(rev)){
         let i=path.findIndex((v,j)=>v!==rev[j]);check(i>=0,"odd cycle fixed");
         if(path[i]<rev[i])parity^=1;
       }
     }
     for(let j=start+1;j<n;j++)if((A[v]>>j&1)&&!(seen>>j&1)){
       path.push(j);go(j,seen|1<<j);path.pop();
     }
   }
   go(start,1<<start);
 }
 return parity
}
let summary=[];
for(let k=2;k<=10;k++){
 let all=new Set(),bins={},terraceCount=0;
 terraces(k,r=>{
   const end=r.at(-1); verifyCuts(k,r);terraceCount++;
   signed(k,r,x=>{
     const z=x.at(-1),closing=z<k;
     check((z%2)===(k*(k-1)/2%2),"endpoint parity");
     if(k%2)check(closing===(end%2===z%2),"odd carry");
     const A=board(k,x),key=A.join(",");
     check(!all.has(key),"duplicate word");all.add(key);
     check(closing===Boolean(A.at(-1)&1),"literal closing arrow");
     const deg=A.map(m=>{let d=0;while(m){m&=m-1;d++}return d});
     check(deg.every(d=>d===k||d===k-1)&&deg[0]===k&&deg.at(-1)===k-1,"degree jump");
     const s=deg.filter((d,i)=>d===k&&(A[i]>>(2*k-1-i)&1)).length;
     check(s===(closing?k-end:end),"intrinsic diameter bucket");
     if(closing)bins[s]=(bins[s]||0)+1;
     if(k<=4)check(hamilton(A)%8===1+4*intersectingPairsParity(A),"mod-8 probe");
   });
 });
 check(Object.values(bins).reduce((a,b)=>a+b,0)===all.size/2,"one close per pair");
 summary.push({k,terraceCount,bins});
}
let seed=8700041;
function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n}
const banks={}, get=k=>banks[k]??=( ()=>{let b=[];terraces(k,r=>b.push(r.slice()));return b})()
let cases=0;
for(let a of [3,5,7,9])for(let b=2;b<=9;b++)for(let trial=0;trial<60;trial++){
 const X=get(a),Y=get(b),x=X[rand(X.length)],y=Y[rand(Y.length)];
 let t=Array.from({length:b},(_,j)=>j?rand(a):0);
 let c=Array.from({length:b},(_,j)=>mod(j%2?-1:1,a));
 if(trial%2&&[3,5,7].includes(a)){
   let d=[1];
   for(let j=1;j<b;j++){
     let vals=j===b-1?[1,a-1]:Array.from({length:a-1},(_,q)=>q+1);
     vals=vals.filter(q=>q!==d.at(-1));d.push(vals[rand(vals.length)])
   }
   c=d;
 }
 check(isTerrace(a*b,stack(a,b,x,y,c,t)),"mixed-radix output");cases++;
}
console.log(JSON.stringify({summary,productExamples:cases}));

const h = [2,3,4,5,6,7].map(counts);
check(h.map(x=>x.numberH).join(",")==="1,2,4,22,87,288","path bins");
console.log(h.map(({k,numberH,H})=>({k,numberH,range:Array.isArray(H)?[H[0][0],H.at(-1)[0]]:[H.min,H.max]})));
