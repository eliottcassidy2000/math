
function hasOpp(a,r){const n=2*r;let s=new Uint8Array(n);s[0]=1;for(const x of a){const t=s.slice();for(let i=0;i<n;i++)if(s[i])t[(i+x)%n]=1;s=t;}return s.slice(0,r).some((v,i)=>v&&s[i+r]);}
function predictedFail(a,r){const n=2*r;if(a.every(x=>x%2===0))return true;for(let t=1;t<r;t+=2){let p=0;const wt=new Uint8Array(n);for(let j=0;j<n;j++){wt[p]=Math.min(j,n-j);p=(p+t)%n;}if(a.reduce((s,x)=>s+wt[x],0)<r)return true;}return false;}
function exhaustive(r,k){let count=0,bad=0,first=null;const a=[];function dfs(lo){if(a.length===k){++count;const f=!hasOpp(a,r);bad+=+f;if(first===null&&f!==predictedFail(a,r))first=a.slice();return;}for(let x=lo;x<=r;x++){a.push(x);dfs(x);a.pop();}}dfs(1);return {r,k,count,bad,first};}
function replay(){let rng=1234567;function rand(n){rng=(Math.imul(1664525,rng)+1013904223)>>>0;return rng%n;}
const table=[];
for(const r of [3,5,11])for(let s=1;s<=Math.floor(r/3);s++){const x=exhaustive(r,r-s);if(x.first)throw Error(JSON.stringify(x));table.push(x);}
const probes=[];
for(const r of [23,29,41,53])for(let s of [2,Math.floor(r/3)])for(let regime of [0,1,2])for(let tic=0;tic<250;tic++){const a=[],k=r-s;
if(regime===0)for(let i=0;i<k;i++)a.push(1+rand(2*r-1));
if(regime===1)for(let i=0;i<k;i++)a.push(i<k-s+1?1:1+rand(2*r-1));
if(regime===2)for(let i=0;i<k;i++)a.push(i<k-s+1?1:1+rand(3));
if((!hasOpp(a,r))!==predictedFail(a,r))throw Error(JSON.stringify({r,s,regime,a}));probes.push(1);}
console.log(JSON.stringify({table,probes:probes.length,firstOutside:[exhaustive(5,3),exhaustive(11,7),exhaustive(11,6),exhaustive(11,5)]}));}
replay();
