"use strict";
const checked = new Map();
function packet(m,p,q){const key=p+":"+q;if(checked.has(key)){if(checked.get(key)!==m)throw Error(key);return;}
 const a=[];for(let x=p;x<=q;x+=2){let ok=x>=3;for(let d=3;ok&&d*d<=x;d+=2)if(x%d===0)ok=false;if(ok)a.push(x);}
 if(a.length!==11||a[0]!==p||a[10]!==q||a.map(x=>x%3).join("")!=="12112212121")throw Error(key);
 let y=0;for(let i=0;i<9;i++){const d=Math.abs(a[i]+a[i+2]-2*a[i+1])/2%3;if(!d)throw Error('inactive');if(d===1)y|=1<<i;}
 if(m!==y)throw Error('mask: '+JSON.stringify([m,y,p,q]));checked.set(key,m);
}
const cube=[[0,19178059,19178179],[73,13483609,13483777],[146,4451389,4451479],[219,7559911,7560013],[292,3072469,3072613],[365,2226517,2226619],[438,12872473,12872683],[511,25219,25309]], full=[[0,477,67,109,476,434977,435139],[1,477,67,109,479,1296787,1296949],[2,477,67,109,473,13539301,13539439],[3,477,67,109,469,356077,356173],[4,477,67,109,461,5415577,5415733],[5,477,67,109,509,207769,207931],[6,477,67,109,413,4065427,4065571],[7,477,67,109,349,2271781,2271883],[8,477,67,109,221,1142269,1142389]], verdict=[[0,1,4317403,4317517],[1,2,9953179,9953287],[2,4,11741287,11741437],[3,8,34980247,34980397],[4,495,14797,14887],[5,479,1296787,1296949],[6,447,28209631,28209787],[7,383,2163703,2163829],[8,255,7265287,7265473]];
for(const row of cube)packet(...row);
for(const [i,m,p,q,n,r,s] of full){packet(m,p,q);packet(n,r,s);if((m^n)!==(1<<i))throw Error('full pair');}
for(const [i,m,p,q] of verdict){packet(m,p,q);if(m!==(1<<i)&&m!==(511^(1<<i)))throw Error('verdict pair');}
console.log({verified:checked.size});
const B=50000000, sieve=new Uint8Array(B+1),pr=[];for(let p=2;p*p<=B;p++)if(!sieve[p])for(let n=p*p;n<=B;n+=p)sieve[n]=1;
for(let p=5;p<=B;p+=2)if(!sieve[p])pr.push(p);
let all=new Map(), wanted=new Map();
let str=[73,146,292], flip=[0];for(let a of str)flip=flip.concat(flip.map(b=>a^b));
const rawId=[..."21212122122"].reduce((v,d,i)=>v|((d==="2")<<i),0);
for(let i=0;i+10<pr.length;i++){let r=0,v=0;for(let j=0;j<11;j++)r|=(+(pr[i+j]%3===2))<<j;
for(let j=0;j<9;j++){let x=(Math.abs(pr[i+j]+pr[i+j+2]-2*pr[i+j+1])/2)%3;if(x===0){v=-1;break;}if(x===1)v|=1<<j;}
let mask=flip.indexOf(v);if(mask<0)continue;
if(!all.has(r))all.set(r,Array(8).fill(null));
let a=all.get(r), p=pr[i],e=pr[i+10];if(!a[mask])a[mask]=[p,e];
if(r===rawId){let prev=wanted.get(v);if(!prev||e-p<prev[1]-prev[0])wanted.set(v,[p,e]);}}
let hist=[];for(let a of all.values()){let c=a.filter(x=>x).length;hist[c]=(hist[c]||0)+1;}
let complete=[...all.entries()].filter(([r,a])=>a.every(x=>x));
const ranked=complete.map(([r,a])=>[r,Math.max(...a.map(z=>z[1]))]).sort((a,b)=>a[1]-b[1]);
if(complete.length!==10||ranked[0][0]!==690||ranked[0][1]!==19178179)throw Error('prefix minimum');
console.log({completeCount:complete.length, first:ranked[0]});