"use strict";

function census(n) {
 const P=[], id=Array.from({length:n},()=>Array(n));
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){id[i][j]=P.length;P.push([i,j]);}
 const m=P.length,N=1<<m,full=N-1,tau=P.map(([i,j])=>id[n-1-j][n-1-i]);
 const refl=x=>tau.reduce((s,j,i)=>s|(((x>>i)&1)<<j),0);
 const cls=new Int32Array(N).fill(-1), C=[], cyc=[];
 function rows(x){let a=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(j===i+1||((x>>id[i][j])&1))a[i]|=1<<j;else a[j]|=1<<i;}return a;}
 for(let x=0;x<N;x++)if(cls[x]<0){let a=rows(x),p=[],k=C.length,g=0;
 function dfs(used){if(p.length===n){let y=0;for(let i=0;i<m;i++){let [j,l]=P[i];y|=((a[p[j]]>>p[l])&1)<<i;}if(cls[y]===-1){cls[y]=k;g++;}else if(cls[y]!==k)throw Error('group');return;}
 let bits=used? a[p.at(-1)]&~used:(1<<n)-1;
 while(bits){let b=bits&-bits;bits^=b;p.push(31-Math.clz32(b));dfs(used|b);p.pop();}}
 dfs(0);C.push(x);let t=n*(n-1)*(n-2)/6;for(let row of a){let d=0;for(;row;row&=row-1)d++;t-=d*(d-1)/2;}cyc.push(t);}
 const sc=C.map((x,k)=>cls[refl(x)]===k), canon=i=>Math.min(i,cls[refl(C[i])]); 
 let blue={},black={},edgesB={},edgesK={},ss=0,bb=0, scP=0, blueLoop=0, blackIntra=0, bc=0,foldBlackLoop=0;
 const s=Array(C.length).fill(0),b=Array(C.length).fill(0);
 for(let x=0;x<N;x++){let r=refl(x),y=x^full;if(x===r)s[cls[x]]++;else b[cls[x]]++;
 if(x>y)continue;
 let i=cls[x],j=cls[y],g=Math.abs(cyc[i]-cyc[j]); 
 let a0=rows(x),cnt=z=>{let d=0;for(;z;z&=z-1)d++;return d;};
 if(cyc[j]-cyc[i]!==cnt(a0[0])-cnt(a0[n-1])-1)throw Error('triangle jump');
 if(x===r){blue[g]=(blue[g]||0)+1;if(i===j)blueLoop++;let k=[i,j].sort((a,b)=>a-b).join(',');edgesB[k]=(edgesB[k]||0)+1;}
 else {if(i===j)blackIntra++;if(x>Math.min(r,r^full))continue;black[g]=(black[g]||0)+1;let u=canon(i),v=canon(j),k=[u,v].sort((a,b)=>a-b).join(',');edgesK[k]=(edgesK[k]||0)+1;
 if(u===v)foldBlackLoop++;if(sc[i]&&sc[j])ss++;else if(sc[i]||sc[j])scP++;else bb++;}
 }
 let by={};for(let i=0;i<C.length;i++){if((s[i]+b[i])%2!==1||sc[i]&&(s[i]%2!==1||b[i]%2!==0)||!sc[i]&&s[i])throw Error('parity'); if(sc[i])by[s[i]]=(by[s[i]]||0)+1;}
 const hist=o=>{let h={};for(let v of Object.values(o))h[v]=(h[v]||0)+1;return h;};
 return {edgesB,edgesK,vertices:C.map((x,i)=>[i,x,s[i],b[i],cyc[i],canon(i)]),n,tilings:N,classes:C.length,sc:sc.filter(Boolean).length,blue,black,ss,scP,bb,blueLoop,blackIntra,foldBlackLoop,blueBundles:hist(edgesB),blackBundles:hist(edgesK),bluePortHist:by};
}

function orbitCounts(n){
 const facts=[1n];for(let i=1;i<=n;i++)facts.push(facts.at(-1)*BigInt(i));
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 let T=0n,S=0n,q=[];
 function rec(r,a) {
 if(r){for(let i=a;i<=r;i++){q.push(i);rec(r-i,i);q.pop();}return;}
 let ord=q.every(x=>x%2===1),rev=q.filter(x=>x===1).length<=1&&q.every(x=>x===1||x%4===2);
 if(!ord&&!rev)return;
 let E=0,z=1n,k=0;
 for(let i=0;i<q.length;i++){if(!i||q[i-1]!==q[i])k=0;z*=BigInt(q[i]*(++k));E+=Math.floor(q[i]/2);for(let j=0;j<i;j++)E+=gcd(q[i],q[j]);}
 let val=(1n<<BigInt(E))*(facts[n]/z);if(ord)T+=val;if(rev)S+=val;
 }
 rec(n,1); if(T%facts[n]||S%facts[n])throw Error('noninteger');
 T/=facts[n]; S/=facts[n];
 return [T,S,(T+S)/2n];
}

function choose(n,k){if(k<0||k>n)return 0;let t=1;for(let j=1;j<=k;j++)t=t*(n-j+1)/j;return t;}
function verifySmall(n){
 const d=census(n),[t,s,u]=orbitCounts(n).map(Number);
 if(t!==d.classes||s!==d.sc||u!==(t+s)/2)throw Error('Burnside disagreement');
 const m=(n-1)*(n-2)/2,O=Math.floor((n-1)**2/4);
 for(let k=0;k<=n-2;k++){
 const b=2**(O-n+2)*((n-2-k)%2===0?choose(n-2,(n-2-k)/2):0);
 const f=2**(m-2*n+5)*(choose(2*n-6,n-3+k-1)+choose(2*n-6,n-3+k+1));
 const divisor=k===0?2:1;
 if((d.blue[k]||0)!==b/divisor||(d.black[k]||0)!==(f-b)/(2*divisor))throw Error('law');
 }
 if(n%2&&d.blueLoop)throw Error('blue loop');
 if(n===5){
 let e={...d.edgesB}, [p,q,r,z]=[0,1,2,3];
 function cut(a,b,w){let key=[a,b].sort((x,y)=>x-y).join(',');e[key]=(e[key]||0)+w;if(e[key]<0)throw Error('rewire');if(!e[key])delete e[key];}
 const degree=x=>d.vertices.map(([i])=>Object.entries(x).reduce((v,[k,w])=>v+w*k.split(',').filter(s=>+s===i).length,0));
 const jumps=x=>Object.entries(x).flatMap(([k,w])=>{let [a,b]=k.split(',').map(Number);return Array(w).fill(Math.abs(d.vertices[a][4]-d.vertices[b][4]));}).sort().join(',');
 cut(p,r,-1);cut(q,z,-1);cut(q,r,1);cut(p,z,1);
 if(degree(e).join()!==degree(d.edgesB).join()||jumps(e)!==jumps(d.edgesB)||Math.max(...Object.values(e))!==2||Math.max(...Object.values(d.edgesB))!==1)throw Error('alias');
 }
 delete d.edgesB;delete d.edgesK;delete d.vertices;return d;
}
for(let n=3;n<=35;n++){
 const [t,s,u]=orbitCounts(n),l=BigInt(Math.floor(n/2));
 const e=l-BigInt(n%2?0:1);
 if((t%(1n<<e))||(s%(1n<<e)))throw Error('node divisibility');
 if((n%4===1||n%4===2)&&n>=5&&u%(1n<<e)!==1n<<(e-1n))throw Error('exact valuation');
}

console.log(JSON.stringify([3,4,5,6,7,8].map(verifySmall),null,2));
