
const check=(b,msg)=>{if(!b)throw Error(msg)};
function packet(n){
 let x=n,k=0,l=0;
 while(x%2n){x=(3n*x+1n)/2n;k++}
 while(x%2n===0n){x/=2n;l++}
 const A=3n**BigInt(k),B=2n**BigInt(k),C=2n**BigInt(l),u=(n+1n)/B;
 check((C*x+1n)%A===0n&&B*((C*x+1n)/A)-1n===n,"packet inverse");
 const delta=B*C-A;
 check(C*(n-x)===delta*u-(C-1n),"carry");
 check(delta>0n?n>=x:n<x,"carry sign");
 return {x,k,l};
}
function receipt(n){
 let x=n,t=0;
 for(let j=1;j<=1000;j++){
   const p=packet(x);x=p.x;t+=p.k+p.l;
   if(x<n)return {j,t,child:Number(x)};
 }
 throw Error("finite test horizon failed");
}
let singles=0,max={j:0},fallback=[];
for(let n=3;n<=200001;n+=2){
 const r=receipt(BigInt(n));
 if(r.j===1)singles++;
 if(r.j>max.j)max={n,...r};
 if(r.j>n-3)fallback.push([n,r.j]);
}
check(singles===71374&&JSON.stringify(fallback)==="[[3,1]]","receipt census");
check(JSON.stringify(receipt(27n))==='{"j":15,"t":59,"child":23}',"27 handoff");
function reader(a,b,t){
 const n=a+b+4,x=n-1;
 let out=Array.from({length:n},(_,i)=>((1<<n)-1)^((1<<(i+1))-1));
 out[a]^=1<<(a+2);out[a+2]^=1<<a;
 for(let i=0;i<a+3;i++)if(i<a||i>=a+t){out[i]^=1<<x;out[x]^=1<<i}
 return out
}
function h(A){
 const n=A.length,all=(1<<n)-1, dp=new Float64Array((all+1)*n);
 for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
 for(let s=1;s<all;s++)for(let bits=s;bits;bits&=bits-1){
   let i=31-Math.clz32(bits&-bits),v=dp[s*n+i];
   if(v)for(let z=A[i]&~s;z;z&=z-1){
     let u=z&-z,j=31-Math.clz32(u);dp[(s|u)*n+j]+=v;
   }
 }
 return dp.subarray(all*n).reduce((a,b)=>a+b,0)
}
let contexts=0;
for(let a=1;a<=9;a++)for(let b=1;a+b<=10;b++)for(let t of [1,2]){
 const H=h(reader(a,b,t));
 check(H===12*2**(a+b)-(12-3*t)*2**a-(3+3*t)*2**b+11,"absolute reader");
 if(t===1)check((H%7===0)===(a%3===0&&b%3===1),"seven rail");
 contexts++;
}
check([0,1,2,3].map(t=>h(reader(0,0,t))).join(",")==="3,5,5,3","triangle slide pulse");
let layer=[85n],set=new Set(layer);check(packet(85n).x===1n,"base");
for(let i=0;i<9;i++){
 let next=[];
 for(let m of layer){
   let cand=[];
   for(let l=m%3n===1n?1:2;l<=6;l+=2){
    const n=(2n**BigInt(l+1)*m-1n)/3n;
    if(n%3n!==0n)cand.push(n);
   }
   check(cand.length===2&&3n*cand[0]<32n*m&&3n*cand[1]<128n*m,"two costs");
   for(let n of cand){
     check(!set.has(n)&&packet(n).x===m,"physical tree child");
     set.add(n);next.push(n);
   }
 }
 layer=next;
}
console.log(JSON.stringify({singles,max,fallback,readerChecks:contexts,subtree:set.size,receipt27:receipt(27n),receipt63:receipt(63n)}));
