#!/usr/bin/env node
"use strict";
// Independently regenerate all 96 cutoff-37 CRT phases and check both orientations.
function guardHeight(H){
 const z=[0,14,26,36,38,48,56,66,68,78,90,104,110],marks=new Set(z),holes=Array.from({length:56},(_,i)=>2*i).filter(h=>!marks.has(h));
 const primes=[];for(let n=2;n<=1999;n++)if(primes.every(p=>p*p>n||n%p))primes.push(n);
 const norm=(a,p)=>{const b=a%p;return b<0?b+p:b;};
 function inv(a,b){const B=b;let x=1,y=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a%b];[x,y]=[y,x-q*y];}if(a!==1)throw "inverse";return norm(x,B);}
 const low=primes.filter(p=>p<=37);
 const opts=low.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>z.every(h=>(r+h)%p)).map(r=>{let x=0,y=0;holes.forEach((h,i)=>{if((r+h)%p===0){if(i<23)x|=1<<i;else y|=1<<(i-23);}});return[r,x,y];}));
 const mod=[1],iv=[];for(const p of low){iv.push(inv(mod.at(-1)%p,p));mod.push(mod.at(-1)*p);}
 const L=mod.at(-1),highBig=BigInt(L),guards=[],aall=(1<<23)-1,ball=(1<<(holes.length-23))-1;
 function go(i,a,x,y){if(i===low.length){if(x===aall&&y===ball)guards.push(a);return;}const p=low[i],m=mod[i],u=iv[i];if(i===low.length-1){for(const[r,s,t] of opts[i])if((x|s)===aall&&(y|t)===ball)guards.push(a+m*norm((r-a%p)*u,p));return;}for(const[r,s,t] of opts[i])go(i+1,a+m*norm((r-a%p)*u,p),x|s,y|t);}
 go(0,0,0,0);if(guards.length!==96||new Set(guards).size!==96||L!==7420738134810||Math.min(...guards)!==10210625813)throw "guard census";
 const baseP=[41,43,47,53],W=baseP.reduce((a,p)=>a*p,1),shift=inv(L%W,W);
 const lookup=primes.filter(p=>p>=41).map(p=>{const ar=new Uint8Array(p).fill(1),c=L%p;for(const x of z)ar[norm(-x,p)]=0;return[p,c,ar];});
 const wr=[];for(let j=0;j<W;j++)if(lookup.slice(0,4).every(([p,c,ar])=>ar[c*(j%p)%p]))wr.push(j);
 function lb(x){let a=0,b=wr.length;while(a<b){const t=(a+b)>>>1;if(wr[t]<x)a=t+1;else b=t;}return a;}
 function pow(a,b,n){let x=1n;for(;b;b>>=1n){if(b&1n)x=x*a%n;a=a*a%n;}return x;}
 function witness(n,b){let d=n-1n,s=0;while(!(d&1n)){d>>=1n;s++;}let x=pow(b,d,n);if(x===1n||x===n-1n)return false;while(--s>0){x=x*x%n;if(x===n-1n)return false;}return true;}
 const orig=[0,0],kinds=[0,0],pre=[0,0],q997=[0,0],q1999=[0,0],old=[0,0],old997=[0,0],mrc=[0,0],remain=[],mrex=[];
 const sieve=lookup.slice(4);const s997=sieve.findIndex(([p])=>p>997);
 for(const a of guards){
   if(a+110>=L)throw "reflection choice";
   const f=Number((H-BigInt(a))/highBig),rev=Number((H-BigInt(L-110-a))/highBig),lo=-1-rev,hi=f,s=norm((a%W)*shift,W),oldlim=1000000000000000n;
   orig[0]+=f+1;orig[1]+=rev+1;
   const oldF=Number((oldlim-BigInt(a))/highBig),oldR=Number((oldlim-BigInt(L-110-a))/highBig);
   old[0]+=oldF+1;old[1]+=oldR+1;
   const local=sieve.map(([p,c,tab])=>[p,c,a%p,tab]);
   for(let q=Math.floor((lo+s)/W);q<=Math.floor((hi+s)/W);q++){
     const b=q*W-s,i0=lb(lo-b),i1=lb(hi-b+1); 
     for(let i=i0;i<i1;i++){
       const k=b+wr[i],side=k<0?1:0,lift=side?-k-1:k;pre[side]++;
       let j=0;for(;j<local.length;j++){if(j===s997){q997[side]++;if(lift<=(side?oldR:oldF))old997[side]++;}
        const [p,c,v,tab]=local[j];if(!tab[norm(v+c*(k%p),p)])break;
       }
       if(j<local.length)continue;q1999[side]++;
       const n=(side?BigInt(L-110-a):BigInt(a))+highBig*BigInt(lift);let bad=false;
       for(const h of z){
         const offset=side?110-h:h,N=n+BigInt(offset);
         for(const B of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n])if(witness(N,B)){bad=true;mrc[side]++;if(mrex.length<10)mrex.push([side,String(n),offset,String(B)]);break;}
         if(bad)break;
       }
       if(!bad)remain.push([side,String(n)]);
     }
   }
 }
 return {H:String(H),L,W,wheel:wr.length,guards:guards.length,orig,pre,q997,q1999,old,old997,mrc,remain,mrex};
}
const out=guardHeight(10000000000000000000n);
if(JSON.stringify(out)!==JSON.stringify({"H":"10000000000000000000","L":7420738134810,"W":4391633,"wheel":1142400,"guards":96,"orig":[129367182,129367180],"pre":[33652265,33652426],"q997":[29183,29582],"q1999":[8421,8561],"old":[12937,12933],"old997":[3,4],"mrc":[8421,8561],"remain":[],"mrex":[[1,"9824678953311300077",96,"2"],[1,"9806238419046297227",110,"2"],[1,"9720469527684163247",110,"2"],[1,"9673785664078073537",96,"2"],[1,"9650454863382230897",96,"2"],[1,"9361179649411067477",110,"2"],[1,"9237928609730008187",110,"2"],[1,"9152137456153469777",96,"2"],[1,"9126261342277387307",96,"2"],[1,"9092786392551259397",110,"2"]]}))throw Error(JSON.stringify(out));
console.log(JSON.stringify(out,null,2));
