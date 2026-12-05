const ok=x=>{if(!x)throw Error('check failed');};
const mod=(a,m)=>((a%m)+m)%m, base=[0,1,2,6,9], vals=Array.from({length:19},(_,i)=>i);
const key=a=>a.slice().sort((x,y)=>x-y).join(',');
function* choose(k,start=0,a=[]){if(!k){yield a;return;}for(let i=start;i<=19-k;i++)yield* choose(k-1,i+1,[...a,i]);}
const dif=a=>new Set(a.flatMap(x=>a.map(y=>mod(x-y,19)))).size;
const bank=new Set([...choose(5)].filter(a=>dif(a)===19).map(key));
const orbit=new Set(vals.slice(1).flatMap(a=>vals.map(b=>key(base.map(x=>mod(a*x+b,19))))));
ok(bank.size===342&&orbit.size===342&&[...bank].every(x=>orbit.has(x)));
const hex=new Set;
for(let a=-2;a<=2;a++)for(let b=-2;b<=2;b++)if(Math.max(Math.abs(a),Math.abs(b),Math.abs(a-b))<=2)hex.add(mod(a+7*b,19));
ok(hex.size===19);
function pi(m){let a=0,b=1,i=0;do{[a,b]=[b,(a+b)%m];i++;}while(a!==0||b!==1);return i;}
ok([3,4,7,19,76,1596,144,24].map(pi).join(',')==='8,6,16,18,18,144,24,24');
const fs=[3,7,57].map(d=>{let n=d*d+1,e=n*d/2,g=Math.ceil((2-(n-e+Math.floor(2*e/5)))/2),f=2-2*g-n+e;return [d,n,e,g,f,2*e-5*f];});
ok(JSON.stringify(fs.map(x=>x.slice(3)))===JSON.stringify([[1,5,5],[29,69,5],[26164,37049,5]]));
const ns=Array.from({length:172},(_,t)=>[t,(15*t-1311)/2]).filter(([t,c])=>t%18===1&&c>=0&&c<=168);
ok(JSON.stringify(ns)==='[[91,27],[109,162]]');
console.log({hexAddresses:hex.size,minimalFiveSiteCovers:bank.size,period1596:pi(1596),genusBudgets:fs,invariantTraceOptions:ns});
