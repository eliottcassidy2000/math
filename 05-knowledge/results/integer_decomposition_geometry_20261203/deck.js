"use strict";
const A=require("node:assert/strict");
function choose(n,k){
 if(n<k||k<0n)return 0n;
 if(k>n-k)k=n-k;
 let v=1n;for(let j=1n;j<=k;j++)v=v*(n-j+1n)/j;
 return v;
}
function prime(n){
 if(n<2n)return false;
 for(let d=2n;d*d<=n;d+=d===2n?1n:2n)if(n%d===0n)return false;
 return true;
}
function factors(n){
 let xs=[];
 for(let d=2n;d*d<=n;d+=d===2n?1n:2n)while(n%d===0n){xs.push(d);n/=d;}
 if(n>1n)xs.push(n);return xs;
}
function binary(n){for(let p=2n;2n*p<=n;p++)if(prime(p)&&prime(n-p))return [p,n-p];return null;}
function ternary(n){for(let p=2n;3n*p<=n;p++)if(prime(p)){
 for(let q=p;p+2n*q<=n;q++)if(prime(q)&&prime(n-p-q))return [p,q,n-p-q];
 }return null;}
function primeParts(n){
 if(n<2n)return null;
 if(prime(n))return [n];
 const bin=binary(n);if(bin)return bin;
 if(n%2n===1n){const a=ternary(n);A.ok(a);return a;}
 const a=ternary(n-3n);A.ok(a);return [3n,...a];
}
function zeck(n){const F=[1n,2n],ans=[];while(F.at(-1)<=n)F.push(F.at(-1)+F.at(-2));
 for(let j=F.length-1;j>=0;j--)if(F[j]<=n){ans.push(F[j]);n-=F[j];}
 return ans;}
function greedy(n,f){
 const ans=[];
 while(n){
   let lo=1n,hi=2n;
   while(f(hi)<=n){lo=hi;hi*=2n;}
   while(hi-lo>1n){const i=(hi+lo)/2n;if(f(i)<=n)lo=i;else hi=i;}
   const v=f(lo), repetitions=n/v;ans.push({index:lo,value:v,repetitions});
   n%=v;
 }
 return ans;
}
function optimal(n,f){
 const vals=[];
 for(let i=1n,v=f(i);v<=n;i++,v=f(i)) vals.push([i,v]);
 const D=new Map([[0n,0n]]),last=new Map();
 for(let x=1n;x<=n;x++){
   let best=x,j=0;
   for(let k=0;k<vals.length&&vals[k][1]<=x;k++){
    const z=D.get(x-vals[k][1])+1n;
    if(z<=best){best=z;j=k;}
   }
   D.set(x,best);last.set(x,j);
 }
 const H=new Map();let r=n;
 while(r){const j=last.get(r);H.set(j,(H.get(j)||0n)+1n);r-=vals[j][1];}
 return [...H].sort((a,b)=>b[0]-a[0]).map(([j,repetitions])=>({index:vals[j][0],value:vals[j][1],repetitions}));
}
const solid={tetrahedron:[2n,1n],cube:[6n,6n],octahedron:[4n,4n],dodecahedron:[18n,27n],icosahedron:[10n,15n]};
const S=(d,i)=>choose(i+d-1n,d);
const length=a=>a.reduce((s,x)=>s+x.repetitions,0n);
function deck(n,sides,d,min=false){
 const fn=min?optimal:greedy;
 const columns={};
 for(const p of sides)columns[p+"-gon"]=fn(n,i=>i+(p-2n)*choose(i,2n));
 for(const [name,[a,b]] of Object.entries(solid))columns[name]=fn(n,i=>i+a*choose(i,2n)+b*choose(i,3n));
 for(const dim of d)columns[dim+"-simplex"]=fn(n,i=>S(dim,i));
 for(const row of Object.values(columns))A.equal(row.reduce((s,x)=>s+x.value*x.repetitions,0n),n);
 return {n,zeckendorf:zeck(n),primeParts:primeParts(n),factorGrid:factors(n),columns};
}
if(process.argv.includes("--check")){
 A.equal(length(optimal(64n,i=>S(4n,i))),8n);
 A.equal(length(optimal(1681n,i=>S(57n,i))),85n);
 const sample=deck(1681n,[3n,4n,5n,6n,7n],[4n,57n],true);
 A.deepEqual(sample.zeckendorf,[1597n,55n,21n,8n]);
 A.deepEqual(sample.primeParts,[3n,11n,1667n]);
 A.deepEqual(sample.factorGrid,[41n,41n]);
 console.log(JSON.stringify(sample,(_,v)=>typeof v==="bigint"?v.toString():v));
} else {
 const args=process.argv.slice(2).filter(s=>s!=="--optimal"),n=BigInt(args[0]||"1681");
 const sides=(args[1]||"3,4,5,6,7").split(",").map(BigInt);
 const dims=(args[2]||"2,3,4,57").split(",").map(BigInt);
 A.ok(n>0n&&sides.every(x=>x>=3n)&&dims.every(x=>x>=1n));
 console.log(JSON.stringify(deck(n,sides,dims,process.argv.includes("--optimal")),(_,v)=>typeof v==="bigint"?v.toString():v,2));
}
