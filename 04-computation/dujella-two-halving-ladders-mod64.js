
function scanHalves(k,N,dyadic=true){
 const comp=new Uint8Array(N+1);for(let a=2;a*a<=N;a++)if(!comp[a])for(let j=a*a;j<=N;j+=a)comp[j]=1;
 const root=[-18326158656n,9384104640n,8942054015n], marks=[[4944926n,-4930n],[789n,-3n],[1106n,290n],[5807829n,-7395n],[145439n,-1n]];
 const seq=1<<k, sq=seq*seq;let nc=0,nh=0,nm=0,filt=Array(k+1).fill(0);
 for(let p=seq+1;p<=N;p+=seq){
 if(comp[p])continue;const P=BigInt(p),m=x=>(x%P+P)%P;
 const R=root.map(m);if(new Set(R).size<3)continue;nc++;
 const b=Math.floor(Math.sqrt(4*p));
 if(Math.ceil((p+1-b)/sq)>Math.floor((p+1+b)/sq))continue;
 nh++;
 function pow(x,e){let v=1n;x=m(x);while(e){if(e&1n)v=v*x%P;x=x*x%P;e>>=1n;}return v;}
 const leg=x=>pow(x,(P-1n)/2n);
 const V=marks.map(row=>row.map(x=>leg(x)));
 const block=[0,1].map(j=>V.reduce((u,R,i)=>u|((R[j]===P-1n?1:0)<<i),0));
 const par=x=>{let n=0;while(x){n^=1;x&=x-1;}return n;};
 if(dyadic){if([2,5,7,15].some(a=>block.every(x=>!par(x&a))))continue;}
 else{const [u,v]=block.map(x=>x&7);if(!u||!v||u===v)continue;}
 nm++;
 let Q=P-1n,s=0;while(!(Q&1n)){Q>>=1n;s++;}
 let z=0n;
 function sqrt(n){n=m(n);if(!n)return 0n;if(leg(n)!==1n)return null;
 if(!z){z=2n;while(leg(z)===1n)z++;}
 let t=pow(n,Q),r=pow(n,(Q+1n)/2n),c=pow(z,Q),v=s;
 while(t!==1n){let i=0,u=t;while(u!==1n){u=u*u%P;i++;}let b=pow(c,1n<<BigInt(v-i-1));r=r*b%P;c=b*b%P;t=t*c%P;v=i;}
 return r;}
 const A2=m(-R.reduce((s,x)=>s+x,0n)),A4=m(R[0]*R[1]+R[0]*R[2]+R[1]*R[2]);
 function half(Pt){
 const [x,y]=Pt;let a=R.map(e=>sqrt(x-e));if(a.some(r=>r===null))return null;
 if(m(a[0]*a[1]*a[2]+y))a[0]=-a[0];
 const u=m(a[0]*a[1]+a[0]*a[2]+a[1]*a[2]),v=m(a[0]+a[1]+a[2]);
 const X=m(x+u),Y=m(-y-v*u);
 if(m(Y*Y-R.reduce((b,e)=>b*(X-e),1n)))throw Error("off curve");
 const l=m((3n*X*X+2n*A2*X+A4)*pow(2n*Y,P-2n));
 const nx=m(l*l-A2-2n*X),ny=m(l*(X-nx)-Y);
 if(nx!==x||ny!==y)throw Error("wrong half");
 return [X,Y];
 }
 let A=[R[0],0n],B=[R[1],0n],j=1;
 for(;j<k;j++){A=half(A);if(!A)break;B=half(B);if(!B)break;filt[j]++;}
 if(j===k)return {k,p,block,nc,nh,nm,filt,A:A.map(String),B:B.map(String)};
 }
 return {k,p:null,N,nc,nh,nm,filt};
}

const root=[-18326158656,9384104640,8942054015];
const xx=[8752256120,-11262980160,14573045640,-4944920640,root[0]];
const h0=[[2188064030n,-7124272297330n],[-2815745040n,-214568724545880n],[3643261410n,-122557804465830n],[-1236230160n,203972501847720n]].map(([x,y])=>Number(8n*y+4n*x));
function G(p){const m=x=>(x%p+p)%p;const rootp=root.map(m),A2=m(-rootp.reduce((u,v)=>u+v)),A4=m(rootp[0]*rootp[1]+rootp[0]*rootp[2]+rootp[1]*rootp[2]);const f=x=>rootp.reduce((u,r)=>m(u*(x-r)),1);
const inverses=[0,1];for(let i=2;i<p;i++)inverses[i]=m(-Math.floor(p/i)*inverses[p%i]);
function add(P,Q){if(!P)return Q;if(!Q)return P;const [x,y]=P,[z,t]=Q;if(x===z&&m(t+y)===0)return null;let s=x===z?m((3*x*x+2*A2*x+A4)*inverses[m(2*y)]):m((t-y)*inverses[m(z-x)]);const a=m(s*s-A2-x-z);return [a,m(s*(x-a)-y)];}
const pts=[null],sq=Array.from({length:p},()=>[]);for(let j=0;j<p;j++)sq[m(j*j)].push(j);for(let i=0;i<p;i++)for(const j of sq[f(i)])pts.push([i,j]);const ref=xx.map((x,i)=>[m(x),m(i===4?0:h0[i])]);
const Q=Array.from({length:32},(_,mask)=>ref.reduce((acc,P,i)=>mask&(1<<i)?add(acc,P):acc,null));
const dbl=(u,k)=>{for(let j=0;j<k;j++)u=add(u,u);return u};
function blind(k){const S=new Set(pts.map(x=>JSON.stringify(dbl(x,k))));return Q.reduce((a,P,i)=>S.has(JSON.stringify(dbl(P,k-1)))?a|(1n<<BigInt(i)):a,0n);}
return {p,n:pts.length,blind,exponent:(()=>{for(let i=0;i<8;i++)if(pts.every(P=>dbl(P,i)===null))return i;return null})()};}
const par=x=>{let n=0;while(x){n^=1;x&=x-1;}return n;};
function dyad(k){let S=0n;
for(let m=0;m<32;m++){if(k===2||k===3){if(m&16)continue;}if(k>=4&&m&24)continue;
const rows=(k===1?[5,17,10]:k<=3?[5,10]:[5]); // forms annihilating T2, or both T2 and T8
if(rows.every(r=>!par(m&r)))S|=1n<<BigInt(m);}
return S;
}
function scan(Gs,use2,k){const dim=k===1?5:k<=3?4:3;let z=use2?dyad(k):(1n<<BigInt(1<<dim))-1n;
for(const g of Gs)z&=g.blind(k);
return Array.from({length:1<<dim},(_,x)=>x).filter(x=>z&(1n<<BigInt(x)));
}

const assert=require("node:assert/strict");
for(const [k,N,d,w,rows] of [[5,134177,true,134177,[4,7]],[6,7182529,true,7182529,[7,4]],[6,2629057,false,2629057,[1,4]]]){
 const a=scanHalves(k,N,d);assert.equal(a.p,w);assert.deepEqual(a.block,rows);console.log(a);
}
const ok=[];
for(let p=3;p<=353;p+=2){
 if([3,5,7,17,29,79,263,433].includes(p))continue;
 let prime=true;for(let j=2;j*j<=p;j++)if(p%j===0){prime=false;break;}if(!prime)continue;
 const g=G(p);if(!(g.blind(6)&(1n<<2n)))ok.push([p,g.n]);
}
assert.deepEqual(ok,[[353,384]]);
console.log(ok);
