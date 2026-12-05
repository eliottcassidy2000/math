console.log((()=>{
// Exact nonnegative-temperature certificates by rational interval arithmetic.
const ps=[2,3,5,7,11,13,17,19,23,29,31], N=293318625600,M=160626866400;
const scale=10n**32n, base=2000n, big=scale**base;
function root(p){
 p=BigInt(p);let lo=0n,hi=scale;
 while(hi-lo>1n){let m=(lo+hi)/2n;if(p*m**base<=big)lo=m;else hi=m;}
 return [lo,hi];
}
const rootp=ps.map(root), profiles=[];
function add(n,j,last,e){profiles.push({n,e});for(let a=1,x=n*ps[j];j<ps.length&&a<=last&&x<=N;a++,x*=ps[j])add(x,j+1,a,[...e,a]);}
add(1,0,40,[]);const own=profiles.find(x=>x.n===N),opp=profiles.find(x=>x.n===M);
const ceil=(x,y)=>(x+y-1n)/y;
function evals(b,direction){
 return b.map((x,i)=>{let p=scale,s=scale;const lut=[s];for(let e=1;e<40;e++){p=direction?ceil(p*x,scale):p*x/scale;s+=p;lut.push(s);}return lut;});
}
function product(e,tab){let a=1n;for(let i=0;i<ps.length;i++)a*=tab[i][e[i]||0];return a;}
let L=ps.map(()=>scale),U=ps.map(()=>scale);
const checkpoint={},dBounds={};
const prior=profiles.find(o=>o.n===240940299600).e, next=[6,3,2,1,1,1,1,1,1];
const before19=profiles.find(o=>o.n===5040).e, after19=profiles.find(o=>o.n===7560).e;
for(let j=0;j<=1200;j++){
 const l=evals(L,false),u=evals(U,true),nlo=product(own.e,l),nhi=product(own.e,u);
 const omin=product(opp.e,l),omax=product(opp.e,u);
 if(j%2===0&&j<=1060)for(const o of profiles)if(o.n!==N&&o.n!==M)
   if(nlo*140n<141n*product(o.e,u))throw Error("other competitor at "+j+" "+o.n);
 if(j<=1060&&j%2===0 && product(prior,l)*product(next,l)*200n<=203n*nhi*nhi)
   throw Error("geometric shadow at "+j);
 if(j%2===0&&j<=1112)for(const o of profiles)if(o.n<7560&&o.n!==5040)
   if(product(before19,l)*140n<141n*product(o.e,u))throw Error("lost early champion");
 if(j===1111||j===1112){
   if(j===1111&&product(after19,l)<=product(before19,u)||j===1112&&product(after19,u)>=product(before19,l))throw Error("wrong early crossing");
   checkpoint[j]=j===1111?"+":"-";
 }
 if(j<=1000&&nlo*600n<601n*omax)throw Error("near contender at "+j);
 if(j===1050||j===1052||j===1200){
   if(j===1050&&nlo<=omax||j>=1052&&nhi>=omin)throw Error("wrong crossing sign");
   checkpoint[j]=j===1050?"+":"-";
 }
 if(j===1000||j===1200)dBounds[j]=[L.map(String),U.map(String)];
 L=L.map((x,i)=>x*rootp[i][0]/scale);U=U.map((x,i)=>ceil(x*rootp[i][1],scale));
}

// Bound log primes via the atanh series, with a geometric tail.
function logP(p){
 let a=BigInt(p-1),b=BigInt(p+1),lo=0n,hi=0n;
 for(let k=1n;k<400n;k+=2n){
  const num=2n*scale*a**k,den=k*b**k;lo+=num/den;hi+=ceil(num,den);
 }
 const tail=ceil(2n*scale*a**401n*b*b,401n*b**401n*(b*b-a*a));
 return [lo,hi+tail];
}
function stats(p,k,j) {
 const index=ps.indexOf(p), [intervalL,intervalU]=dBounds[j].map(a=>a.map(BigInt));
 let qlo=intervalL[index],qhi=intervalU[index];
 let aL=scale,aU=scale,denL=scale,denU=scale,numL=0n,numU=0n;
 for(let i=1;i<=k;i++){
   aL=aL*qlo/scale;aU=ceil(aU*qhi,scale);
   denL+=aL;denU+=aU;numL+=BigInt(i)*aL;numU+=BigInt(i)*aU;
 }
 const meanHi=ceil(numU*scale,denL);
 const dHi=logP(23)[1]-(BigInt(k+1)*scale-meanHi)*logP(p)[0]/scale;
 aL=aL*qlo/scale;aU=ceil(aU*qhi,scale);
 const wLo=aL*scale*scale/(denU*intervalU[ps.indexOf(23)]);
 const wHi=ceil(aU*scale*scale,denL*intervalL[ps.indexOf(23)]);
 return [dHi,wLo,wHi];
}
const P=stats(2,5,1000), Q=stats(3,3,1000), R=stats(7,1,1000), Ps=stats(2,5,1200), Rs=stats(7,1,1200);
if(!(P[0]<6n*scale/100n && Q[0]<-30n*scale/100n && R[0]<-22n*scale/100n &&
 P[2]<201n*scale/1000n && Ps[0]<0n && Rs[1]>48n*scale/100n))throw Error("derivative bounds");
return {comparisons:profiles.length,checkpoint};

})());
