
"use strict";
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
function gcd(a,b){return b?gcd(b,a%b):a;}
const tang=(x,n)=>gcd(x,n)*gcd(x+1,n)===n;
for(let a=1;a<=15;a++)for(let b=2;b<=40;b++){
 const coarse=Array.from({length:b},(_,i)=>+tang(i,b)).reduce((x,y)=>x+y,0)*a;
 let fine=0,added=0;
 for(let k=0;k<a*b;k++){if(tang(k,a*b)){fine++;eq(tang(k%b,b),true);}else if(tang(k%b,b))added++;}
 eq(added,coarse-fine);
 if(a===11&&b===11)eq([fine,coarse,added],[2,22,20]);
}
const cells=[];
for(let k=0;k<44;k++){
 const a=k%11,t=(k-a)/11,d=t===0?11:33,j=t===0?a:a+11*(t-1);
 eq(j%11,a);cells.push(d+":"+j);
}
eq(new Set(cells).size,44);
const N=203**2,S=new Int32Array(N+1);
for(let d=1;d*2<=N;d++)for(let m=d*2;m<=N;m+=d)S[m]+=d;
const fibers=Object.fromEntries([44,200,204].map(q=>[q,[]]));
for(let n=2;n<=N;n++)if(fibers[S[n]])fibers[S[n]].push(n);
eq(fibers,{44:[82,1849],200:[394,39601],204:[132]});
eq([S[132],S[140],S[200]],[204,196,265]);
const mix=[];
for(let n=2;n<=N;n++)if(S[n]>=196&&S[n]<=204){
 let m=n,q=[];for(let p=2;p<=m;p++)if(m%p===0){let e=0;while(m%p===0){m/=p;e++;}q.push(e);}
 if(q.sort().join()==="1,1,2")mix.push([n,S[n]]);
}
eq(mix,[[132,204],[140,196]]);
eq([4+12+44+132,4+20+28+140],[192,192]);
for(let t=-6;t<=6;t++)eq(10*(10*t**3)**2,(10*t*t)**3);
console.log("PASS: exact Ford coarsening, marked row fold, typed aliquot fibers, and four-sheet cubic bound");
