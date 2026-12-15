
function main(N){
 const sieve=new Uint8Array(N);for(let j=2;j*j<N;j++)if(!sieve[j])for(let i=j*j;i<N;i+=j)sieve[i]=1;
 const p=[];for(let i=3;i<N;i+=2)if(!sieve[i])p.push(i);
 const z=p.slice(1).map((x,i)=>(x-p[i])/2),gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
 function S(t,i){let g=0,m=Infinity,M=0,q=0;for(let j=0;j<=t;j++){const x=z[i+j];g=gcd(g,x-z[i]);m=Math.min(m,x);M=Math.max(M,x);if((t&j)===j)q^=x;}
 if(!g)return [0];let a=[];for(let v=(q&(g&-g))?g:0;v<=M-m;v+=2*g)a.push(v);return a;}
 const step=x=>x.slice(1).map((a,i)=>Math.abs(a-x[i]));let groups={},seed={},hist={};
 for(let i=0;i<z.length-5;i++){
 if(![S(2,i+1),S(2,i+2)].every(x=>x.length===2&&x[0]===1&&x[1]===3))continue;
 const R=[2,3,4,5].map(t=>Array.from({length:6-t},(_,j)=>S(t,i+j)));
 if(JSON.stringify(R[0])!=="[[0],[1,3],[1,3],[0]]")continue;
 const actual=step(step(z.slice(i,i+6))), s=JSON.stringify(actual),key=JSON.stringify(R);
 (groups[key]??={})[s]??=p.slice(i,i+7);
 seed[s]??=p.slice(i,i+7);hist[s]=(hist[s]??0)+1;
 }
 return {N,seed,hist,shared:Object.values(groups).filter(x=>Object.keys(x).length>1),target:Object.entries(groups).find(([k,o])=>Object.values(o).some(p=>p[0]===389))};
}

const a=main(5000000);const assert=require("node:assert/strict");assert.equal(Object.keys(a.target[1]).length,4);console.log(a.target);console.log(a.hist);
