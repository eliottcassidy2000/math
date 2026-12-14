// Exact presence profiles in Erdős's existing capped-projection relaxation.
// Uses the same 65,600 prime labels, q=30, P=64, M=256 and r=31.
// With H=floor(n/(P*M))-1, the minimum scores by H mod 4 are
// 2044,1788,2300,1788; subtract 32 to get the odd-sibling toll.
// Therefore the necessary source gaps by phase are 4028,3516,4540,3516.
// This does not assert the seven projected prices equal the joint word price.
function tables(){
 const T=[];
 for(let h=0;h<8;h++){
  const A=new Int8Array(16384).fill(99), aa=[0,1,2].map(i=>(h-i+4)%4);
  const ps=[...new Set(Array.from({length:32},(_,g)=>[0,1,2].reduce((m,i)=>(((16+h-i)&g)===g)?m|(1<<i):m,0)))].filter(Boolean);
  const hits=ps.map(x=>Array.from({length:7},(_,j)=>((x&(j+1)).toString(2).match(/1/g)?.length??0)%2));
  function go(i,k,c){if(i===ps.length){let z=c.reduce((a,b,j)=>a+(b<<(2*j)),0);A[z]=Math.min(A[z],k);return;}for(let j=0;j<=3;j++)go(i+1,k+j,c.map((v,a)=>Math.min(3,v+j*hits[i][a])));}
  go(0,0,Array(7).fill(0));
  for(let i=0;i<7;i++)for(let z=16383;z>=0;z--)if((z>>(2*i)&3)!==3)A[z]=Math.min(A[z],A[z+(1<<(2*i))]);T.push(A);
 }return T;
}

function gate(P,M,r,q){
const N=P*(4*M+1),lim=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+1)),z=new Uint8Array((lim>>1)+1),a=new Uint8Array(N);
for(let p=3;p*p<=lim;p+=2)if(!z[p>>1])for(let j=p*p;j<=lim;j+=2*p)z[j>>1]=1;
let n=0;for(let p=3;p<=lim&&n<N;p+=2)if(!z[p>>1])a[n++]=(p>>1)&1;if(n!==N)throw Error('short sieve');
const mask=(1n<<BigInt(M))-1n,C=Array.from({length:P},()=>[]);
for(let y=0;y<P;y++){let x=0n;for(let t=0;t<=4*M;t++){x=((x<<1n)|BigInt(a[t*P+y]))&mask;
 if(t>=M-1){let v=x;for(let j=1;j<M;j*=2)v=(v^(v<<BigInt(j)))&mask;
 const h=v.toString(16).padStart(M/4,'0'),u=new Uint32Array(M/32);
 for(let j=0;j<u.length;j++)u[j]=parseInt(h.slice(h.length-(j+1)*8,h.length-j*8),16); C[y].push(u);}}}

const K=[0,...Array.from({length:P-r-1},(_,j)=>r+1+j)];
const X=Array.from({length:q},(_,j)=>K[Math.floor((j+.5)*K.length/q)]);
const one=new Set([0]);for(let e=1;e<=r+1;e++)for(let j=0;j<P;j++){let b=0;for(let l=0;l<q;l++)if((((X[l]-e)&(P-1))&j)===j)b|=1<<l;one.add(b);}
const two=new Set(one),Q=[...one];for(let i=0;i<Q.length;i++)for(let j=0;j<i;j++)two.add(Q[i]^Q[j]);
const cost=x=>x===0?0:one.has(x)?1:two.has(x)?2:3;
const tab=tables(), by=Array(8).fill(Infinity), byAt=Array(8); let u=12*M,at=null, uv=12*M; const out=Array.from({length:3},()=>new Uint32Array(M));
for(let s=0;s<P;s++)for(let w=0;w<=M;w++){
 out.forEach(x=>x.fill(0));
 for(let l=0;l<q;l++){const y=(s-X[l]+P)%P,off=1+Math.floor((s-y-1)/P);
  if(Math.floor((s-y-r-1)/P)!==off-1)throw Error("borrow");
  for(let f=0;f<3;f++){const col=C[y][w+off+f*M];
   for(let j=0;j<col.length;j++)for(let b=col[j];b;b&=b-1)out[f][32*j+31-Math.clz32(b&-b)]|=1<<l;}
 }
 let scores=Array(8).fill(0), generic=0;for(let j=0;j<M;j++){const a=out[0][j],b=out[1][j],d=out[2][j], v=[a,b,a^b,d,a^d,b^d,a^b^d].map(cost);let code=v.reduce((s,x,k)=>s+(x<<(2*k)),0);for(let t=0;t<8;t++)scores[t]+=tab[t][code];generic+=Math.ceil(v.reduce((s,x)=>s+x,0)/4);}
 for(let t=0;t<8;t++)if(scores[t]<by[t]){by[t]=scores[t];byAt[t]=[s,w];}
 const c=Math.min(...scores);if(c<u){u=c;at=[s,w,scores];}if(generic<uv)uv=generic;
}
return {P,M,r,q,N,u,uv,at,by,byAt,toll:u-r-1,one:one.size,two:two.size};
}
const answer=gate(64,256,31,30);
console.log(answer);
if(answer.by.join()!=="2044,1788,2300,1788,2044,1788,2300,1788")throw Error(JSON.stringify(answer));
