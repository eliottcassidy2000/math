function primes(n){let a=[];for(let p=3;p<=n;p+=2){if(a.every(q=>q*q>p||p%q))a.push(p)}return a}
function graph(C,hub=49){
 let S=new Set(C),L=[[hub,hub]],map=new Map([[hub+","+hub,0]]),edges=[],rev=[];
 for(let i=0;i<L.length;i++){let [a,b]=L[i],es=[];for(let c of [2*b-a-1,2*b-a+1])if(S.has(c)){let k=b+","+c,j=map.get(k);if(j===undefined){j=L.length;L.push([b,c]);map.set(k,j)}es.push(j);(rev[j]??=[]).push(i)}edges.push(es)}
 let keep=new Set([0]),q=[0];for(let i=0;i<q.length;i++)for(let j of rev[q[i]]??[])if(!keep.has(j)){keep.add(j);q.push(j)}
 let ids=[...keep].sort((a,b)=>a-b),id=new Map(ids.map((x,i)=>[x,i])),G=ids.map(i=>edges[i].filter(j=>keep.has(j)).map(j=>id.get(j))),pts=[...new Set(ids.flatMap(i=>L[i]))].sort((a,b)=>a-b);
 return{G,L:ids.map(i=>L[i]),pts}
}
function power(G,it=220){let v=Array(G.length).fill(1),r=1;for(let k=0;k<it;k++){let a=G.map((es,i)=>v[i]+es.reduce((s,j)=>s+v[j],0));let m=Math.max(...a);v=a.map(x=>x/m);r=m-1;}return r}
function exact(G,it=2200){let v=Array(G.length).fill(1n);for(let k=0;k<it;k++)v=G.map((es,i)=>v[i]+es.reduce((s,j)=>s+v[j],0n));const M=10n**12n,quot=G.map((es,i)=>{let a=M*es.reduce((s,j)=>s+v[j],0n),b=v[i];return[a/b,(a+b-1n)/b]});return [quot.reduce((a,b)=>a<b[0]?a:b[0],quot[0][0]).toString(),quot.reduce((a,b)=>a>b[1]?a:b[1],quot[0][1]).toString()]}

function rat(seq,n){const p=1000000007n,mod=x=>(x%p+p)%p;function pow(a,e){let r=1n;for(;e;e>>=1n,a=mod(a*a))if(e&1n)r=mod(r*a);return r}
let C=[1n],B=[1n],L=0,m=1,b=1n;
for(let i=0;i<seq.length;i++){let d=mod(seq[i]);for(let j=1;j<=L;j++)d=mod(d+(C[j]??0n)*seq[i-j]);if(!d){m++;continue};let T=C.slice(),c=mod(d*pow(b,p-2n));while(C.length<B.length+m)C.push(0n);for(let j=0;j<B.length;j++)C[j+m]=mod(C[j+m]-c*B[j]);if(2*L<=i){L=i+1-L;B=T;b=d;m=1}else m++;}let Q=C.slice(0,L+1).map(x=>x>p/2n?x-p:x),P=[];let last=-1;
for(let i=0;i<seq.length;i++){let z=0n;for(let j=0;j<Q.length&&j<=i;j++)z+=Q[j]*seq[i-j];if(z)last=i;P.push(z)}if(last>=seq.length-n)throw Error("not exact");return {P:P.slice(0,last+1).map(String),Q:Q.map(String),zeros:seq.length-last-1}}
function seq(G,i,j,r,N){let w=Array(G.length).fill(0n);w[j]=1n;let a=[];for(let n=0;n<=r+4*N;n++){if(n>=r&&(n-r)%4===0)a.push(w[i]);w=G.map(es=>es.reduce((s,k)=>s+w[k],0n))}return a}

const B=[4,5,7,10,14,17,19,20,25,32,38,43,47,49,50,52,53,55,59,64,68,70,73,77,80,82,83,85,88,92,94,95,97,98],C=[4,5,7,10,14,17,19,20,25,32,38,43,47,49,50,52,53,55,59,64,68,70,73,77,80,82,83,85,88,92,94,95,97,98,104,115,127,140,154,169,185,202,218,235,253,272,290,307,325,344,362,379,395,410,424,437,449,460,470,479,487,494,500,505,509,512,514,515],old=graph(B),newG=graph(C);
if(!B.every(v=>C.includes(v))||old.G.length!==88||newG.G.length!==162)throw Error("support");
for(let p of primes(C.length)){let seen=new Set(C.map(x=>(x%p+p)%p));if(seen.size===p)throw Error("not admissible");}
let ids=new Set(old.L.map(x=>x.join())),outside=newG.L.map((x,i)=>ids.has(x.join())?-1:i).filter(i=>i>=0),O=new Set(outside);
let out=[],inn=[],branch=[];for(let i=0;i<newG.G.length;i++){if(O.has(i)&&newG.G[i].length!==1)branch.push([newG.L[i],newG.G[i].map(j=>newG.L[j])]);for(let j of newG.G[i]){if(!O.has(i)&&O.has(j))out.push([newG.L[i],newG.L[j]]);if(O.has(i)&&!O.has(j))inn.push([newG.L[i],newG.L[j]]);}}
if(out.length!==1||inn.length!==1||branch.length!==1)throw Error("corridor");
let map=new Map(newG.L.map((s,i)=>[s.join(),i])),u0=map.get("70,77"),v0=map.get("77,70"),b0=map.get("515,514");
function walk(start,goal){let n=0,i=start;while(i!==goal){if(newG.G[i].length!==1)throw Error("branch");i=newG.G[i][0];if(++n>1000)throw Error("loop")}return n}
let inLen=1+walk(newG.G[u0].find(j=>O.has(j)),b0),outLen=newG.G[b0].map(j=>{let q=j,n=1;while(q!==b0&&q!==v0){if(newG.G[q].length!==1)throw Error("branch");q=newG.G[q][0];if(++n>1000)throw Error("loop")}return [newG.L[q],n]});
console.log({out,inn,branch,inLen,outLen,oldBound:exact(old.G,4000),newBound:exact(newG.G,4000)});
let om=new Map(old.L.map((s,i)=>[s.join(),i])),u=om.get("70,77"),v=om.get("77,70");
let A=seq(old.G,0,u,7,220),D=seq(old.G,v,0,7,220),Bseq=seq(old.G,v,u,14,220),R=seq(old.G,0,0,0,220),N=seq(newG.G,0,0,0,220);
if(A.some((x,i)=>x!==D[i]))throw Error("reflection");
let rr=rat(R,88),aa=rat(A,88),bb=rat(Bseq,88),nn=rat(N,162);
let Z=Array(N.length).fill(0n);for(let i=0;i<N.length;i++){let n=i-22;if(n>=0){let s=0n;for(let j=0;j<=n;j++)s+=A[j]*D[n-j];Z[i]+=s;for(let j=0;j<=n;j++)Z[i]+=Bseq[j]*Z[n-j];}if(i>0)Z[i]+=Z[i-1];if(Z[i]+R[i]!==N[i])throw Error("resolvent "+i);}
console.log({rr,aa,bb,nn,firstDifference:Z.findIndex(x=>x!==0n),differences:Z.slice(22,33).map(String)});
