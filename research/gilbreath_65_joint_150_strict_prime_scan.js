function scan(X, As, w, pair){
if(!Number.isSafeInteger(X)||X<23||X+300>=3474749660383)throw Error('Outside deterministic range');
const pr=[], sv=new Uint8Array(1000);for(let n=2;n<1000;n++)if(!sv[n]){pr.push(n);for(let m=n*n;m<1000;m+=n)sv[m]=1;}

function MR(x){
 if(x<2)return false;if(x===2)return true;if(x%2===0)return false;
 if(x<1000)return !sv[x];
 const n=BigInt(x),d0=n-1n;let d=d0,s=0;while(d%2n===0n){d/=2n;s++;}
 for(let a of [2n,3n,5n,7n,11n,13n]){
  if(a>=n)continue;let y=1n,b=a,t=d;
  while(t){if(t&1n)y=y*b%n;b=b*b%n;t>>=1n;}
  if(y===1n||y===d0)continue;
  let ok=false;for(let j=1;j<s;j++){y=y*y%n;if(y===d0){ok=true;break;}}
  if(!ok)return false;
 }return true;
}
return As.map(A=>{
 const bad=pr.map(p=>{let m=new Uint8Array(p);for(let h of A)m[(p-h%p)%p]=1;return m;});
 let m=1,R=[0];
 for(let i=0;i<w;i++){const p=pr[i],B=[];for(let r of R)for(let j=0;j<p;j++){let z=r+j*m;if(!bad[i][z%p])B.push(z);}R=B;m*=p;}
 let counts=[0,0,0],found=[],firstMarked=null,minIntervening=100;
 const set=new Set(A);
 let g=Array.from({length:(A.at(-1))/2},(_,i)=>2*i).filter(h=>!set.has(h)&&(!pair||h<130||h>150));g.sort((a,b)=>Math.abs(a-A[7]/2)-Math.abs(b-A[7]/2));
 function isGood(y){if(y<=pr[w-1])return false;counts[0]++;for(let i=w;i<pr.length;i++)if(bad[i][y%pr[i]])return false;counts[1]++;if(!A.every(h=>MR(y+h)))return false;counts[2]++;firstMarked??=y;return true;}
 for(let y=3;y<=pr[w-1];y+=2)if(A.every(h=>MR(y+h))){counts[2]++;firstMarked??=y;let s=g.reduce((c,h)=>c+Number(MR(y+h)),0);if(!s)found.push(y);minIntervening=Math.min(s,minIntervening);}
 for(let u=0;u<=X;u+=m)for(let r of R){let y=u+r;if(y>X||!isGood(y))continue;let s=g.reduce((c,h)=>c+Number(MR(y+h)),0);if(!s)found.push(y);minIntervening=Math.min(s,minIntervening);}
 return {A,residues:R.length,wheel:m,counts,firstMarked,minIntervening,found};});
}
const U=[0,2,15,18,29,32,54,65], V=[0,2,14,20,27,33,54,65];
const joint=[[...U,...V.map(x=>x+75)],[...V,...U.map(x=>x+75)]].map(A=>A.map(x=>2*x));
const strict=[[0,1,25,36,124,142,145,150],[0,1,22,40,121,144,145,150],[0,5,8,26,114,125,149,150],[0,5,6,29,110,128,149,150]].map(A=>A.map(x=>2*x));
console.log(JSON.stringify({joint:scan(10**12,joint,10,true),strict:scan(Number(process.argv[2]||10**10),strict,8,false)},null,2));
