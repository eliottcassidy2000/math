
const P=274177,Q=2521;
const B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026];
const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961], I=[440,145,406,255];
const oldB=new Set(B),oldA=new Set(A);
function sqs(p){const S=new Uint8Array(p);for(let x=0;x<p;x++)S[x*x%p]=1;return S;}
const sb=sqs(P),sa=sqs(Q);
function pp(a,n,p){let z=1;for(;n;n>>>=1,a=a*a%p)if(n&1)z=z*a%p;return z;}
function small(k){return I.map(i=>{const n=i+8,a=pp(2,pp(2,n-1,1260),Q),C=pp(2,2*n+3,Q),x=(a+1+C*k)%Q;return sa[(x*x%Q-a*a%Q-1+2*Q)%Q];});}
function large(k){const b=[];for(let C=2**19%P,j=0;j<64;j++,C=C*4%P){const x=(2+C*k)%P;b.push(sb[(x*x-2+P)%P]);}return b;}
const G=[];for(let g=1;g<=32;g++)for(let r=0;r<4;r++){
 const E=[];for(let i=r;i<(g===32?32:64);i+=4){const j=(i+g)%64;if((i>>2)!==(j>>2)) E.push([i,j]);}
 if(E.length)G.push([g,r,E.length,E]);}
const seen=new Uint8Array(P), mult0=[], mult1=[], columns=[], retained=new Int32Array(G.length),retainedL=new Int32Array(G.length);
function add(b,m0,m1,oL,oA,isSmall){const row=G.map(([, , ,e])=>e.reduce((z,[i,j])=>z+(b[isSmall?i%4:i]^b[isSmall?j%4:j]),0));
 if(oL||oA)row.forEach((x,k)=>{retained[k]+=x*(oL+oA);retainedL[k]+=x*oL;});
 if(m1){mult0.push(m0);mult1.push(m1);columns.push(row);}
}
for(let k=1;k<P;k++)if(!seen[k]){let m=0,j=k;for(let t=0;t<16;t++,j=j*256%P){seen[j]=1;m+=oldB.has(j);}
 add(large(k),16-m,16-m,m,0,false);}
const smallCounts=new Map();for(let k=0;k<Q;k++){const b=small(k),r=b.join("");if(!smallCounts.has(r))smallCounts.set(r,[b,0,0]);smallCounts.get(r)[oldA.has(k)?2:1]++;}
for(const [b,m,o] of smallCounts.values())add(b,0,m,0,o,true);
const F=G.map((_,i)=>Uint8Array.from(columns,row=>row[i]));
const n=columns.length;
function ledger(w,s,mixed,m,bonus=0){
 const H=new Uint32Array(1+G.reduce((z,g,i)=>z+g[2]*w[i],0)),mult=mixed?mult1:mult0;
 let max=0;for(let j=0;j<n;j++){let h=0;for(let i=0;i<G.length;i++)h+=w[i]*F[i][j];H[h]+=mult[j];if(mult[j])max=Math.max(max,h);}
 const old=w.reduce((z,x,i)=>z+x*(mixed?retained:retainedL)[i],0),D=H.length-1;
 let c=0,l=m,t=0,R=D*(2*s+1)+bonus-old;
 for(let h=max;h>0;h--){let a=Math.min(l,H[h]),b=Math.min(H[h],Math.max(0,Math.ceil(R/h)));c+=a*h;l-=a;t+=b;R-=b*h;}
 return {max,D,old,paid:c,deficit:D*(2*s+1)+bonus-old-c,bound:t};
}

const U=[79,92,93,90,96,90,82,91,89,80,100,88,98,113,89,90,78,82,103,92,99,89,84,85,83,81,103,104,102,96,76,76,94,96,100,89,92,87,113,108,105,112,99,102,95,102,106,108,109,109,90,112,99,111,97,104,103,96,96,107,91,106,82,84,81,83,126,107,96,104,93,100,98,94,83,86,82,78,87,87,71,71,103,94,94,91,92,97,95,89,105,109,107,117,89,90,87,87,89,83,98,81,102,92,89,103,88,86,86,63,86,86,103,107,92,87,86,86,96,102,102,94],V=[82,96,97,90,110,90,80,86,85,84,92,102,93,99,94,93,80,80,100,101,99,102,87,90,89,88,106,109,110,90,76,73,101,99,95,88,88,90,110,105,105,110,92,100,92,91,99,101,109,109,99,107,108,104,97,97,99,97,89,109,90,105,85,84,86,88,125,101,99,103,94,103,105,94,84,88,85,81,92,91,80,80,97,89,95,89,89,92,94,92,101,103,99,101,96,94,95,93,81,81,94,83,94,90,88,93,81,89,85,65,92,89,101,101,87,84,95,85,96,100,102,96];

function adj(w){
 const A=Array.from({length:64},()=>Array(64).fill(0));
 G.forEach(([, , ,e],k)=>{for(const [i,j] of e){A[i][j]=A[j][i]=w[k];}});
 return A;
}
function pd(A,t){
 const n=A.length, M=A.map((row,i)=>row.map((x,j)=>BigInt(x+(i===j?t:0))));let prev=1n;
 for(let k=0;k<n;k++){
   let d=M[k][k];if(d<=0n)return false;
   for(let i=k+1;i<n;i++)for(let j=i;j<n;j++){
     const x=d*M[i][j]-M[i][k]*M[k][j];if(x%prev!==0n)throw Error("integer residue");M[i][j]=M[j][i]=x/prev;
   }
   prev=d;
 }
 return true;
}
function certify(w){
 const A=adj(w);let lo=0,hi=10000;
 if(!pd(A,hi))throw Error("upper shift");
 while(hi-lo>1){const z=(hi+lo)>>1;if(pd(A,z))hi=z;else lo=z;}
 return {shift:hi,bonus:90080-16*hi,base:90080};
}

const W2=[92,97,97,90,90,91,87,94,93,87,97,93,95,100,92,92,89,89,101,101,100,99,92,88,88,92,96,103,97,101,91,92,97,98,94,93,89,93,98,99,100,96,86,88,86,94,101,100,100,100,98,94,92,94,95,100,99,97,93,97,93,92,94,94,91,91,95,96,93,95,94,93,94,94,97,100,97,93,91,90,91,92,95,90,84,91,91,88,89,92,90,90,91,100,96,94,93,93,96,88,91,89,97,94,93,97,88,97,88,97,94,94,90,90,98,90,95,90,102,97,97,104];
const S2=adj(W2);
if(!pd(S2,406))throw Error("positive definiteness");
const surplus=180160/2-16*406;
const budgets=[5000,10000,20000,50000], expect=[[19546,19541],[39196,39191],[78615,78610],[197822,197813]];
const tab=budgets.map((s,i)=>{
 const [x,y]=expect[i];
 const a=ledger(W2,s,false,x-1,surplus),b=ledger(W2,s,true,y-1,surplus);
 if(a.D!==180160||b.D!==180160||a.deficit<=0||b.deficit<=0||a.bound!==x||b.bound!==y)throw Error(JSON.stringify([s,a,b]));
 return [s,a.bound,b.bound,a.deficit,b.deficit];
});
console.log({shift:406,surplus,tab});
