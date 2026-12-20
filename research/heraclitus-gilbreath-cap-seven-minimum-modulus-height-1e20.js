#!/usr/bin/env node
"use strict";
// Replays only the two minimum-modulus cap-seven guard classes and their reversals.
function minimalHeight(H){
 const z=[0,14,26,36,38,48,56,66,68,78,90,104,110],m=new Set(z),L=1889753189610,Lb=BigInt(L),a0=[1003093216403,1288301476223];
 const primes=[];for(let n=2;n<=1999;n++)if(primes.every(p=>p*p>n||n%p))primes.push(n);
 const norm=(a,p)=>{const b=a%p;return b<0?b+p:b;};
 function inv(a,b){const B=b;let x=1,y=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a%b];[x,y]=[y,x-q*y];}if(a!==1)throw "inverse";return norm(x,B);}
 const low=primes.filter(p=>p<=41&&p!==7&&p!==23);
 if(low.reduce((a,c)=>a*c,1)!==L)throw "modulus";
 for(const a of a0){if(z.some(h=>low.some(p=>(a+h)%p===0)))throw "mark";for(let h=0;h<=110;h+=2)if(!m.has(h)&&low.every(p=>(a+h)%p))throw "hole";}
 const base=[7,23,43,47,53],W=base.reduce((a,p)=>a*p,1),u=inv(L%W,W);
 function make(p){const t=new Uint8Array(p).fill(1);for(const x of z)t[norm(-x,p)]=0;return [p,L%p,t];}
 const wp=base.map(make),rest=primes.filter(p=>p>53).map(make);
 let wr=[0],prod=1;
 for(const [p,c,tab] of wp){const a=[];for(const j of wr)for(let x=j;x<prod*p;x+=prod)if(tab[c*(x%p)%p])a.push(x);prod*=p;wr=a;}wr.sort((a,b)=>a-b);
 function lb(x){let a=0,b=wr.length;while(a<b){const m=(a+b)>>>1;if(wr[m]<x)a=m+1;else b=m;}return a;}
 function pow(a,b,n){let q=1n;for(;b;b>>=1n){if(b&1n)q=q*a%n;a=a*a%n;}return q;}
 function witness(n,b){let d=n-1n,s=0;while(!(d&1n)){d>>=1n;s++;}let x=pow(b,d,n);if(x===1n||x===n-1n)return false;while(--s>0){x=x*x%n;if(x===n-1n)return false;}return true;}
 const orig=[0,0],screen=[0,0],final=[0,0],old=[0,0],mrc=[0,0],rem=[],examples=[];
 for(const a of a0){const reverse=L-110-a,f=Number((H-BigInt(a))/Lb),r=Number((H-BigInt(reverse))/Lb),lo=-1-r,hi=f,s=norm((a%W)*u,W);
  orig[0]+=f+1;orig[1]+=r+1;
  const rows=rest.map(([p,c,tab])=>[p,c,a%p,tab]);
  for(let q=Math.floor((lo+s)/W);q<=Math.floor((hi+s)/W);q++){const o=q*W-s,loi=lb(lo-o),hii=lb(hi-o+1);
    for(let i=loi;i<hii;i++){
      const k=o+wr[i],side=k<0?1:0,j=side?-1-k:k;
      screen[side]++;
      let l=0;for(;l<rows.length;l++){const [p,c,v,tab]=rows[l];if(!tab[norm(v+c*(k%p),p)])break;}
      if(l!==rows.length)continue;
      final[side]++;const n=BigInt(side?reverse:a)+Lb*BigInt(j);if(n<=10000000000000000000n)old[side]++;
      let found=false;for(const h of z){const offset=side?110-h:h,N=n+BigInt(offset);for(const B of [2n,3n,5n,7n,11n,13n,17n])if(witness(N,B)){found=true;mrc[side]++;if(examples.length<12)examples.push([side,String(n),offset,String(B)]);break;}if(found)break;}
      if(!found)rem.push([side,String(n)]);
    }
  }
 }
 return {H:String(H),L,W,wheel:wr.length,orig,screen,final,mrc,old,rem,examples};
}
const out=minimalHeight(100000000000000000000n);
const expected={"H":"100000000000000000000","L":1889753189610,"W":17245193,"wheel":816000,"orig":[105833926,105833926],"screen":[5007763,5007792],"final":[1273,1294],"mrc":[1273,1294],"old":[130,117],"rem":[],"examples":[[1,"99930971595874253447",110,"2"],[1,"99523739232279246497",96,"2"],[1,"99499726138498872227",110,"2"],[1,"99365224844981570087",96,"2"],[1,"99248234004519194207",110,"2"],[1,"99215388204330582797",110,"2"],[1,"98970568788863417687",110,"2"],[1,"98776761370996584917",110,"2"],[1,"98667998515921770977",110,"2"],[1,"98333931726568894397",110,"2"],[1,"98048531751108044147",110,"2"],[1,"97998096128230542857",110,"2"]]};
if(JSON.stringify(out)!==JSON.stringify(expected))throw Error(JSON.stringify(out));
console.log(JSON.stringify(out,null,2));
