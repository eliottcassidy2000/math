function occupation(N,b,unit=false){
const n=Math.ceil(N/2), f=new Int32Array(n), deg=new Int32Array(n), head=new Int32Array(n).fill(-1), next=new Int32Array(n);
function step(x){let y=3*x+b;if(!Number.isSafeInteger(y))throw Error("unsafe");while(y%2===0)y/=2;return y}
let hi=0,maxReturn=0;
for(let i=0;i<n;i++){let x=2*i+1,k=0;do{x=step(x);hi=Math.max(hi,x);if(++k>10000)throw Error("return")}while(x>N);maxReturn=Math.max(maxReturn,k);f[i]=(x-1)/2;deg[f[i]]++;next[i]=head[f[i]];head[f[i]]=i;}
let queue=new Int32Array(n),r=0,w=0;
for(let i=0;i<n;i++)if(!deg[i])queue[w++]=i;
while(r<w){let v=queue[r++];if(--deg[f[v]]===0)queue[w++]=f[v];}
let tin=new Int32Array(n).fill(-1),tout=new Int32Array(n),order=new Int32Array(n),clock=0,cycles=[];
for(let i=0;i<n;i++)if(deg[i]&&tin[i]<0){
let cycle=[],v=i;do{cycle.push(v);v=f[v]}while(v!==i);
cycles.push(cycle.map(z=>2*z+1));
let start=clock;
for(let c of cycle){tin[c]=clock;order[clock++]=c;
let stack=[[c,head[c]]];while(stack.length){let t=stack.at(-1),u=t[1];if(u===-1){tout[t[0]]=clock;stack.pop();continue;}t[1]=next[u];if(deg[u])continue;tin[u]=clock;order[clock++]=u;stack.push([u,head[u]]);}}
for(let c of cycle){tin[c]=start;tout[c]=clock;}
}
if(clock!==n)throw Error("Euler");
let cap=1;while(cap<n)cap*=2;let mx=new Int32Array(2*cap),lazy=new Int32Array(2*cap);
function add(z,l,r,a,c){if(a<=l&&r<=c){mx[z]++;lazy[z]++;return;}let mid=(l+r)>>1;if(a<mid)add(z*2,l,mid,a,c);if(c>mid)add(z*2+1,mid,r,a,c);mx[z]=lazy[z]+Math.max(mx[z*2],mx[z*2+1]);}
function witness(H){let z=1;while(z<cap)z=mx[z*2]>=mx[z*2+1]?2*z:2*z+1;let x=order[z-cap];while(2*x+1>H||(unit&&(2*x+1)%3===0))x=f[x];return 2*x+1;}
let checks=[],records=[],prev=0;
for(let i=0;i<n;i++){let H=2*i+1;if(!unit||H%3!==0)add(1,0,cap,tin[i],tout[i]);if(mx[1]>prev){records.push([H,mx[1],witness(H)]);prev=mx[1];}if([13121,26243,52427,104855,262143,524287,1048575].includes(H))checks.push([H,mx[1],witness(H)]);}
function brute(H){let best=0,bestX=0;for(let x=1;x<=H;x+=2){if(unit&&x%3===0)continue;let a=x,s=new Set,c=0;while(!s.has(a)){s.add(a);if(a<=H&&(!unit||a%3!==0))c++;a=step(a);}if(c>best){best=c;bestX=x;}}return [H,best,bestX];}
return {b,N,unit,n,hi,maxReturn,cycles,checks,recordCount:records.length,records:records.slice(-10),brute:[brute(13121),brute(26243)]};
}
function pairProfile(H1,H2,b){
 let by=new Map();
 for(let x=1;x<=H2;x+=2)if(x%3){
  let y=x,A=0,T=0,seen=new Set();
  while(!seen.has(y)){seen.add(y);if(y<=H1)A++;if(y<=H2)T++;let z=3*y+b;if(!Number.isSafeInteger(z))throw Error("unsafe");while(z%2===0)z/=2;y=z}
  if(!by.has(A)||by.get(A).T<T)by.set(A,{A,T,x});
 }
 let out=[],m=-1;
 for(let a of [...by.values()].sort((a,b)=>b.A-a.A))if(a.T>m){out.push(a);m=a.T;}
 return out;
}
for(let b of [1,-1]){
 for(let unit of [false,true]){
  let out=occupation(1048575,b,unit);
  let want=unit?(b===1?[69,77,88,100,113,125,130]:[70,77,80,89,107,115,126]):(b===1?[70,78,89,101,114,126,131]:[71,77,81,90,107,116,127]);
  if(String(out.checks.map(x=>x[1]))!==String(want))throw Error("profile");
  if(out.brute.some((r,i)=>r[1]!==out.checks[i][1]))throw Error("direct mismatch");
  console.log(out);
 }
 let p=pairProfile(13122,26244,b);
 let want=b===1?[[69,73],[66,77]]:[[70,72],[69,73],[64,77]];
 if(JSON.stringify(p.map(({A,T})=>[A,T]))!==JSON.stringify(want))throw Error("Pareto");
 console.log(p);
}
