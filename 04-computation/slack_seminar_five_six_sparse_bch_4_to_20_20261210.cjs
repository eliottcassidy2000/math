'use strict';
const rows=[{"s":4,"P":"13","t":[0,1,2,9,13],"tested":1,"step":1},{"s":5,"P":"25","t":[0,1,4,19,22],"step":3},{"s":6,"P":"43","t":[0,11,22,47,10],"tested":1,"step":11},{"s":7,"P":"83","t":[0,5,10,81,36],"tested":1,"step":5},{"s":8,"P":"11d","t":[0,1,2,96,62],"tested":1,"step":1},{"s":9,"P":"211","t":[0,1,2,402,340],"tested":1,"step":1},{"s":10,"P":"409","t":[0,13,26,813,292],"tested":1,"step":13},{"s":11,"P":"805","t":[0,5,10,31,547],"tested":1,"step":5},{"s":12,"P":"1053","t":[0,31,62,2367,2054],"tested":2,"step":31},{"s":13,"P":"201b","t":[0,1,2,5474,118],"tested":1,"step":1},{"s":14,"P":"402b","t":[0,35,70,759,241],"tested":4,"step":35},{"s":15,"P":"8003","t":[0,17,34,5430,15185],"tested":3,"step":17},{"s":16,"P":"1002d","t":[0,13,26,15788,2296],"tested":1,"step":13},{"s":17,"P":"20009","t":[0,5,10,33275,82224],"tested":1,"step":5},{"s":18,"P":"40027","t":[0,13,26,152792,906],"tested":1,"step":13},{"s":19,"P":"80027","t":[0,1,2,518981,331056],"tested":1,"step":1},{"s":20,"P":"100009","t":[0,17,34,754317,292864],"tested":6,"step":17}];
const g=(a,b)=>b?g(b,a%b):a;
for(const {s,P,t,step} of rows){
 const p=parseInt(P,16),n=(1<<s)-1,exp=new Uint32Array(n),seen=new Uint8Array(n+1);
 let x=1;for(let j=0;j<n;j++){if(!x||seen[x])throw Error("cycle "+s);seen[x]=1;exp[j]=x;x<<=1;if(x&(1<<s))x^=p;}
 if(x!==1||g(step,n)!==1||new Set(t).size!==5)throw Error("parameters "+s);
 const wanted=new Set();
 for(let j=0;j<s;j++){wanted.add((1<<j)%n);wanted.add((3*(1<<j))%n);}
 if(wanted.size!==2*s)throw Error("degree "+s);
 for(let i=0;i<n;i++){
   let y=0;for(const k of t)y^=exp[(i*k)%n];
   if((y===0)!==wanted.has(i))throw Error("zeros "+s+":"+i);
 }
 const extended=new Set(t);
 for(const k of t){const u=(k+step)%n;if(extended.has(u))extended.delete(u);else extended.add(u);}
 if(extended.size!==6)throw Error("six taps "+s);
 console.log(JSON.stringify({s,n,k:n-2*s,step,even:[...extended].sort((a,b)=>a-b)}));
}
