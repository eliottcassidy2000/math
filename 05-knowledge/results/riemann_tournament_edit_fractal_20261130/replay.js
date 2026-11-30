'use strict';
const A=require('node:assert/strict');
function factor(n){let f=[];for(let p=2;p*p<=n;p++)if(n%p===0){f.push(p);n/=p;if(n%p===0)return null;}if(n>1)f.push(n);return f;}
function test(N){let A=[],B=[];for(let n=1;n<=N;n++){let f=factor(n);if(f)(f.length%2?A:B).push([n,f]);}
let D=A.map(([n,f])=>B.map(([m,g],j)=>f.length+g.length-2*f.filter(p=>g.includes(p)).length<=3?j:-1).filter(j=>j>=0));
let m=Array(B.length).fill(-1),labels=Array(B.length).fill(-1);
function go(i,i0){for(let j of D[i])if(labels[j]!==i0){labels[j]=i0;if(m[j]<0||go(m[j],i0)){m[j]=i;return true;}}return false;}
let z=0;for(let i=0;i<A.length;i++)z+=go(i,i);return [N,A.length,B.length,z,Math.min(A.length,B.length)-z];}
function board(j,bits){const n=3*j+2,a=Array(n).fill(0);
for(let x=0;x<n;x++)for(let y=x+1;y<n;y++){
 let f=x===0?(y===1):x===1?true:!(Math.floor((x-2)/3)===Math.floor((y-2)/3)&&((x-2)%3===0)&&y===x+2&&(bits>>(Math.floor((x-2)/3))&1));
 if(f)a[x]|=1<<y;else a[y]|=1<<x;
}return a;}
function hp(a){let n=a.length,M=1<<n,d=new Float64Array(M*n);for(let j=0;j<n;j++)d[(1<<j)*n+j]=1;for(let s=1;s<M;s++)for(let t=s;t;t&=t-1){let j=31-Math.clz32(t&-t),x=d[s*n+j];if(x)for(let u=a[j]&~s;u;u&=u-1){let k=31-Math.clz32(u&-u);d[(s|(1<<k))*n+k]+=x;}}let h=0;for(let j=0;j<n;j++)h+=d[(M-1)*n+j];return h}

for(let j=1;j<=4;j++)for(let b=0;b<(1<<j);b++){
 const k=b.toString(2).split('1').length-1;
 A.equal(hp(board(j,b)),3**k*(1+2**(3*j-k)));
}
const N=4096, mu=Array(N+1).fill(0);mu[1]=1;
let live=[1];
for(let p=2;p<=N;p++)if(factor(p)?.length===1){
 let D=live.filter(n=>n*p<=N);
 for(let n of D){A.equal(mu[n*p],0);mu[n*p]=-mu[n];}
 live.push(...D.map(n=>n*p));
}
for(let n=1;n<=N;n++){
 const f=factor(n);A.equal(mu[n],f?f.length%2?-1:1:0);
}
function merge(L,R){
 let [nL,sL,tL,eL]=L,[nR,sR,tR,eR]=R;
 return [nL+nR,sL+sR,tL+tR+nR*sL,eL+eR+2*sL*tR+nR*sL*sL];
}
function dyad(lo,hi){
 if(lo===hi){let s=mu[lo];return {p:[1,s,s,s*s],u:s?[lo]:[],m:[]};}
 let mid=(lo+hi)>>1,L=dyad(lo,mid),R=dyad(mid+1,hi),m=L.m.concat(R.m);
 let r=0;if(L.u.length&&R.u.length&&mu[L.u[0]]!==mu[R.u[0]]){
   const w=Math.min(L.u.length,R.u.length);
   for(;r<w;r++)m.push([L.u[L.u.length-1-r],R.u[r]]);
 }
 const u=L.u.slice(0,L.u.length-r).concat(R.u.slice(r)),p=merge(L.p,R.p);
 A.equal(u.length,Math.abs(p[1]));return {p,u,m};
}
for(let j=0;j<=12;j++){
 let n=2**j,S=0,T=0,E=0;for(let i=1;i<=n;i++){S+=mu[i];T+=S;E+=S*S;}
 const z=dyad(1,n);A.deepEqual(z.p,[n,S,T,E]);
 let seen=new Set(),stack=[],L=new Map(z.m),R=new Map(z.m.map(([i,k])=>[k,i]));
 for(let i=1;i<=n;i++){
  if(L.has(i)){A(!seen.has(i));seen.add(i);stack.push(L.get(i));}
  if(R.has(i)){A(!seen.has(i));seen.add(i);A.equal(i,stack.pop());A.equal(mu[i]+mu[R.get(i)],0);}
 }
 A.equal(stack.length,0);
 if(j>=1){const t=test(n);A.equal(t.at(-1),0);console.log('root',...z.p,'radius3',t[3]);}
}
for(let n=2;n<=512;n++)A.equal(test(n).at(-1),0);
console.log('30 strong-board DP checks, 4096 Euler coefficients, dyadic cancellation and matching through 4096; all cuts through 512 also saturated.');

const W=1n<<40n;
function logRatioBounds(u,v){ // 1<=u/v<=2
 let a=u-v,b=u+v,x=a,y=b,low=0n;
 for(let i=0n;i<48n;i++,x*=a*a,y*=b*b)low+=2n*W*x/((2n*i+1n)*y);
 return [low,low+49n]; // series tail at z<=1/3 is < 1/W
}
function wp(p,B){
 p=BigInt(p);B=BigInt(B);let d=1n,k=0n;while(2n*d<=p){d*=2n;k++;}
 let [l,h]=logRatioBounds(p,d),[l2,h2]=logRatioBounds(2n,1n);
 let lo=B*(l+k*l2)/W,hi=B*(h+k*h2)/W;A.equal(lo,hi);return lo;
}
for(let p=2;p<=256;p++)if(factor(p)?.length===1){
 for(let b=0;b<=9;b++){
  let w=wp(p,2**b),v=wp(p,2**(b+1))-2n*w;A(v===0n||v===1n);
 }
}
console.log('540 exact prime-log precision refinements (48-term rational atanh bounds).');
