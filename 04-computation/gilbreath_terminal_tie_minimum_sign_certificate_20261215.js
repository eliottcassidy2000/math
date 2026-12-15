const N=20000, max=230000, S=new Uint8Array(max+1),P=[];
for(let p=2;p<=max&&P.length<=N;p++)if(!S[p]){P.push(p);for(let i=p*p;i<=max;i+=p)S[i]=1}
const A=new Int32Array(N+1);
let ties=0,full=3,back=3,opt=3,baseOnly=0,most=0,csWorst=0,sumRoots=0,hist={},optAt=[],noTie=[];
const count=x=>{let c=0;while(x){x&=x-1n;c++}return c};
function minset(rows,t){
 const covers=Array(t).fill(0n);rows.forEach((m,i)=>{for(let k=0;k<t;k++)if(m&(1n<<BigInt(k)))covers[k]|=1n<<BigInt(i)});
 const ord=rows.map((x,i)=>i).sort((i,j)=>count(rows[i])-count(rows[j]));
 const memo=new Map([[0n,[0,0n]]]);
 function rec(mask){
   if(memo.has(mask))return memo.get(mask);
   const i=ord.find(j=>mask&(1n<<BigInt(j)));let best=[1e9,0n];
   for(let k=0;k<t;k++)if(rows[i]&(1n<<BigInt(k))){
      const [n,s]=rec(mask&~covers[k]);if(n+1<best[0])best=[n+1,s|(1n<<BigInt(k))];
   }
   memo.set(mask,best);return best;
 }
 return rec((1n<<BigInt(rows.length))-1n);
}
for(let n=0;n<=N;n++){
 let x=P[n],prev=A[0],firstTie=0; A[0]=x; const ds=[];
 for(let r=1;r<=n;r++){
   if(r>=2&&!firstTie)ds.push(prev);
   const old=A[r];x=Math.abs(x-prev);A[r]=x;prev=old;
   if(x===0&&!firstTie)firstTie=r;
 }
 if(n<5)continue;
 if(!firstTie){noTie.push([n,P[n]]);continue}
 const t=ds.length,gap=P[n]-P[n-1],ell=[1],trace=[gap];
 for(let j=0;j<t;j++){ell.push(Math.max(0,ell[j]-ds[j]));trace.push(Math.abs(trace[j]-ds[j]));}
 if(trace[t]!==0)throw Error("terminal");
 let vals=new Set([0]);for(let j=t-1;j>=0;j--){const z=new Set;for(const v of vals){if(ds[j]+v>=ell[j])z.add(ds[j]+v);if(ds[j]-v>=ell[j])z.add(ds[j]-v)}vals=z}
 if(!vals.has(gap))throw Error("missing");
 let b=0;for(let j=0;j<t-1;j++)if(trace[j+1]>0&&ds[j]-trace[j+1]>=ell[j])b++;
 const rows=[];for(const v of vals)if(v!==gap){let n=v,m=0n;for(let j=0;j<t-1;j++){if(Math.sign(n-ds[j])!==Math.sign(trace[j]-ds[j]))m|=1n<<BigInt(j);n=Math.abs(n-ds[j]);}if(!m)throw Error("indistinct"); rows.push(m)}
 const [o,selection]=minset(rows,t-1);
 if(rows.some(m=>!(m&selection))||o>b)throw Error("incomplete");
 opt+=o+1;full+=t;back+=b+1;ties++;sumRoots+=vals.size;if(o===0)baseOnly++;hist[o]=(hist[o]||0)+1;if(o>most){most=o;optAt=[P[n]]}else if(o===most)optAt.push(P[n]);csWorst=Math.max(csWorst,vals.size);
}

if(P[N]!==224743||ties!==19996||full!==121232||back!==81837||opt!==52979||most!==5||baseOnly!==1713)throw Error('census');
console.log({ties,full,back,opt,baseOnly,most,csWorst,sumRoots,hist,optAt,noTie});
