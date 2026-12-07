function gcd(a,b){return b?gcd(b,a%b):a;}
function cycles(f){let S=new Set(),all=[];for(let i=0;i<f.length;i++){if(S.has(i))continue;let t=i,path=[],ix=new Map();while(!S.has(t)){ix.set(t,path.length);S.add(t);path.push(t);t=f[t];}if(ix.has(t))all.push(path.slice(ix.get(t)));}return all;}
function clock(m,eps=1){let inv=(m+1)/2,u=Array.from({length:m},(_,x)=>x*inv%m),v=u.map((_,x)=>((3*x+eps+m)*inv)%m),g=u.map((_,x)=>(3*x+eps+m)%m);let c=cycles(g).map(x=>x.length).sort((a,b)=>a-b);return{m,c,num:2**c.filter(n=>n>1).length};}
function fib(m){let a=0,b=1,k=0;do{[a,b]=[b,(a+b)%m];k++;}while(a||b!==1);return k;}
function relHist(m){let f=Array.from({length:m},(_,x)=>x*2%m),d={};for(let c of cycles(f))d[c.length]=(d[c.length]||0)+1;return d;}
function fiber(n,edges,L){
 let g=Array.from({length:n},()=>[]);for(let [a,b] of edges){g[a].push(b);g[b].push(a);}
 let seen=new Set(),free=0,ans=1;for(let x=0;x<n;x++)if(!seen.has(x)){
  let q=[x];seen.add(x);let z=0,l=0;for(let i=0;i<q.length;i++){let u=q[i];z+=g[u].length;l+=(L>>u)&1;for(let v of g[u])if(!seen.has(v)){seen.add(v);q.push(v);}}
  z/=2;if(z>q.length||l>1||(z===q.length&&l))return 0;
  if(z===q.length)ans*=2;else if(!l){free++;ans*=q.length;}
 }
 if(free&1)return 0;for(let i=free-1;i>0;i-=2)ans*=i;return ans;
}
function audit(n){
 let map=new Map(),f=Array(n),E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 function rec(i){if(i<n){for(let v=0;v<n;v++){f[i]=v;rec(i+1);}return;}
 let e=0,L=0;for(let j=0;j<n;j++)if(f[j]===j)L|=1<<j;
 E.forEach(([a,b],j)=>{if((f[a]===b)!==(f[b]===a))e|=1<<j;});
 let key=e*(1<<n)+L;map.set(key,(map.get(key)||0)+1);}
 rec(0);for(let k=0;k<1<<(E.length+n);k++){let L=k&((1<<n)-1),e=k>>n;if((map.get(k)||0)!==fiber(n,E.filter((_,j)=>e>>j&1),L))throw Error('failure');}
 return [n,n**n,map.size];
}
function branchAudit(m){let x=clock(m),inv=(m+1)/2,seen=new Set();for(let mask=0;mask<1<<m;mask++){let f=Array.from({length:m},(_,j)=>(((mask>>j&1)?3*j+1:j)*inv)%m);if(new Set(f).size===m)seen.add(f.join(","));}if(x.num!==seen.size)throw Error('bad branch count');return x;}
for(let n=1;n<=6;n++)console.log(audit(n));
for(let m of [3,5,7,9,11,13,15])console.log(branchAudit(m));
for(let m of [7,19,21,23,27,31,63,133,189])console.log(clock(m));
console.log([3,7,8,21,24].map(m=>[m,fib(m),relHist(m)]));