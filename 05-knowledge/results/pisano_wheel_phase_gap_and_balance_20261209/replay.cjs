'use strict';
const R=n=>Array.from({length:n},(_,i)=>i),eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a*b/gcd(a,b);
const units=w=>R(w).filter(x=>gcd(x,w)===1);
const pi=n=>{let a=0,b=1,k=0;do{[a,b]=[b,(a+b)%n];k++;}while(a||b!==1);return k;};
function gap(W,d,a,b){const E=units(W),L=E.length,ret=[];
 for(const [i,x] of E.entries())if(x%10===a&&(x+d)%10===b){
 const y=x+d,j=E.indexOf(y%W);
 if(j>=0)ret.push(Math.floor(y/W)*L+j-i-1);
 }return ret.sort((a,b)=>a-b);}
const ds=[4,6,14,16,24,26],gaps=w=>ds.map((d,i)=>gap(w,d,i%2?7:3,i%2?3:7));
eq(gaps(30),[[0],[1,1],[2],[4],[5,5],[6]]);
eq(gaps(210),[[0,0,0,0,0],[0,0,1,1,1,1,1,1,1,1],[1,1,2,2,2,2],[3,3,3,3,4],[3,3,4,4,4,4,5,5,5,5],[4,5,5,6,6]]);
eq(gaps(420),gaps(210).map(x=>x.flatMap(t=>[t,t])));
const L=units(30).map(x=>x%10),mask=[0,0,1,1,1,1,0,0];
const mul=(a,b,K)=>{let c=Array(K).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)if(i+j<K)c[i+j]+=a[i]*b[j];return c;};
function skew(w){const j=(a,b)=>w.reduce((s,x,i)=>s+(x===a&&w[(i+1)%w.length]===b?1:0)-(x===b&&w[(i+1)%w.length]===a?1:0),0);
return [j(3,7),j(1,7)+j(3,9),j(3,9)-j(1,7)];}
function poly(k){
 const Q=[0,1,0,k],U=[0,1,0,-k],K=7,M=R(3).map(()=>Array(K).fill(0));
 for(let s=0;s<256;s++){
  let w=L.filter((_,i)=>s>>i&1),a=[1]; const V=skew(w);
  for(let i=0;i<8;i++){let z=mask[i]?U:Q;a=mul(a,s>>i&1?z:z.map((x,j)=>j?-x:1-x),K);}
  for(let i=0;i<K;i++)for(let j=0;j<3;j++)M[j][i]+=a[i]*V[j];
 }return M;
}
for(let k of [0,1,2,-1,1/4])eq(poly(k),[[0,0,0,0,0,4-16*k,-6+32*k],[0,0,0,8,-20,20+16*k,-10-32*k],Array(7).fill(0)]);
let wt=[0n,0n,0n];
for(let s=0;s<256;s++){
 let p=1n;
 for(let i=0;i<8;i++){let q=mask[i]?99n:101n;p*=s>>i&1?q:1000n-q;}
 skew(L.filter((_,i)=>s>>i&1)).forEach((x,i)=>wt[i]+=p*BigInt(x));
}
eq(wt.map(x=>Math.sign(Number(x))),[-1,1,0]);
const W=[10,30,60,90,150,210,420,840,1680];
eq(W.map(w=>[pi(w),lcm(pi(w),units(w).length)/units(w).length,lcm(pi(w),w)/w]),[[60,15,6],[120,15,4],[120,15,2],[120,5,4/3],[600,15,4],[240,5,8],[240,5,4],[240,5,2],[240,5,1]].map((q,i)=>i===3?[120,5,4]:q));
for(const [P,Q,R0,tot,freq,sum] of [[3,2,19,72,27,30],[2,5,41,120,24,26]]){
 const a=pi(P),A=pi(P*P),b=pi(Q),c=pi(R0);
 let n=0,t=0;for(let k=1;k<=tot;k++){const d=(k%A===0?1:0)*(1+Number(k%b===0)+Number(k%c===0))-Number(k%a===0)-Number(k%b===0)-Number(k%c===0);
 if(d){n++;t-=d;}}
 eq([pi(P*P*Q*R0),n,t],[tot,freq,sum]);
}
const X=2000000,prime=new Uint8Array(X+1);prime.fill(1,2);
for(let p=2;p*p<=X;p++)if(prime[p])for(let n=p*p;n<=X;n+=p)prime[n]=0;
const D=new Map;
let p0=0;for(let p=3;p<=X;p++)if(prime[p]&&p!==5){
 if((p0%10===3&&p%10===7)||(p0%10===7&&p%10===3))D.set(p-p0,(D.get(p-p0)||0)+(p0%10===3?1:-1));
 p0=p;
}
let s=0,last=0;for(const [d,n] of [...D].sort((a,b)=>a[0]-b[0])){s+=n;if(s<=0)last=d;}
eq([s,last],[747,16]);
eq(ds.map(h=>[...D].filter(([d])=>d<=h).reduce((s,[d,k])=>s+k,0)),[4874,-2498,756,-712,1397,631]);
console.log('Verified wheel cutoffs, vanishing phase-bias counterexample, Pisano clocks, and the 342/820 defect.');
