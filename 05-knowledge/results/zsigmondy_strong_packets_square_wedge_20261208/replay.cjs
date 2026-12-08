
"use strict";
const P=Array.from({length:100},(_,i)=>i).filter(p=>p>=2&&!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0));
function ord(p){let x=2%p,d=1;while(x!==1){x=x*2%p;d++;}return d;}
function fact(N,bank){const out={};for(const p of bank){const q=BigInt(p);while(N%q===0n){N/=q;out[p]=(out[p]??0)+1;}}return {out,rest:N};}
function smooth(B,s){const d=B.filter(p=>p!==2).map(ord), cap=Math.max(6,...d);return Array.from({length:cap},(_,i)=>i+1).filter(n=>fact((1n<<BigInt(n))+BigInt(s),B).rest===1n);}
function wedge(m){const ep=m%4===1?1:-1,n=(m-ep)/4,x=3*n+ep;return {ep,n,x,b:n&1};}
const edges=[];
for(let i=1;i<P.length;i++)for(let j=i+1;j<P.length;j++){const p=P[i],q=P[j],s=Math.sqrt(p+q)/2;if(!Number.isInteger(s))continue;const a=wedge(p),b=wedge(q);if(a.ep+b.ep!==0||a.n+b.n!==s*s||a.x+b.x!==3*s*s||(a.b^b.b)!==(s&1))throw Error("lift");edges.push([p,q,s,a.b,b.b]);}

function frame(n,k){let a=Array(n).fill(0);for(let i=0;i<n-1;i++)a[i]|=1<<(i+1);
let l=0;for(let i=0;i<n;i++)for(let j=i+2;j<n;j++,l++)if((k>>l)&1)a[j]|=1<<i;else a[i]|=1<<j;return a;}
function H(a){let n=a.length,F=(1<<n)-1,D=new Int32Array((F+1)*n),ans=0;for(let j=0;j<n;j++)D[(1<<j)*n+j]=1;for(let s=1;s<F;s++)for(let x=s;x;x&=x-1){let k=31-Math.clz32(x&-x),v=D[s*n+k];if(v)for(let y=a[k]&~s;y;y&=y-1){let z=y&-y;D[(s|z)*n+31-Math.clz32(z)]+=v;}}for(let j=0;j<n;j++)ans+=D[F*n+j];return ans;}
const exact={},birth={};
for(let n=3;n<=7;n++)for(let k=0;k<1<<((n-1)*(n-2)/2);k++){
 const a=frame(n,k),h=H(a);
 for(const p of P.slice(1))if(h%p===0&&!birth[p])birth[p]={n,h,a};
 if(P.includes(h)&&!exact[h])exact[h]={n,a};
}

const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
eq([9,25].map(k=>[smooth(P.slice(0,k),-1),smooth(P.slice(0,k),1)]),[[[1,2,3,4,6,8,12],[1,2,3,4,5,6,9]],[[1,2,3,4,5,6,8,9,10,11,12,18,20],[1,2,3,4,5,6,7,9,10]]]);
eq(P.slice(1).map(p=>[p,ord(p)]),[[3,2],[5,4],[7,3],[11,10],[13,12],[17,8],[19,18],[23,11],[29,28],[31,5],[37,36],[41,20],[43,14],[47,23],[53,52],[59,58],[61,60],[67,66],[71,35],[73,9],[79,39],[83,82],[89,11],[97,48]]);
eq(P.slice(1).map(p=>birth[p].n),[3,4,7,5,5,6,6,6,6,6,6,6,6,7,7,7,7,7,7,7,7,7,7,7]);
eq(P.slice(1).filter(p=>!exact[p]),[7]);
eq(birth[7].h,35);
eq([edges.filter(e=>e[2]%2).length,edges.filter(e=>!(e[2]%2)&&e[3]).length,edges.filter(e=>!(e[2]%2)&&!e[3]).length],[10,6,4]);
for(const p of [23,89])eq(ord(p),11);
eq([wedge(23).n,wedge(89).n],[6,22]);
function apex(s,U){const n=s+1,a=Array.from({length:n},(_,i)=>((1<<n)-(1<<(i+1)))|(!U.includes(i)?1<<n:0));return [...a,U.reduce((q,j)=>q|1<<j,0)];}
for(let s=4;s<=12;s++){let j=Math.floor(s/2),k=s+1-j;eq(H(apex(s,[0,j,k])),2**s-1);eq(H(apex(s,[0])),2**s+1);}
console.log("PASS: exact first-9/25 smooth indices, strong-factor births, Mersenne cores and square-sum wedge lifts");
