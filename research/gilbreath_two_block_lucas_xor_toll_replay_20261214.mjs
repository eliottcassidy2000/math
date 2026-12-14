
function gate(P,M,r,q){
const N=P*(3*M+1),lim=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+1)),z=new Uint8Array((lim>>1)+1),a=new Uint8Array(N);
for(let p=3;p*p<=lim;p+=2)if(!z[p>>1])for(let j=p*p;j<=lim;j+=2*p)z[j>>1]=1;
let n=0;for(let p=3;p<=lim&&n<N;p+=2)if(!z[p>>1])a[n++]=(p>>1)&1;if(n!==N)throw Error('short sieve');
const mask=(1n<<BigInt(M))-1n,C=Array.from({length:P},()=>[]);
for(let y=0;y<P;y++){let x=0n;for(let t=0;t<=3*M;t++){x=((x<<1n)|BigInt(a[t*P+y]))&mask;
 if(t>=M-1){let v=x;for(let j=1;j<M;j*=2)v=(v^(v<<BigInt(j)))&mask;
 const h=v.toString(16).padStart(M/4,'0'),u=new Uint32Array(M/32);
 for(let j=0;j<u.length;j++)u[j]=parseInt(h.slice(h.length-(j+1)*8,h.length-j*8),16); C[y].push(u);}}}

const K=[0,...Array.from({length:P-r-1},(_,j)=>r+1+j)];
const X=Array.from({length:q},(_,j)=>K[Math.floor((j+.5)*K.length/q)]);
const one=new Set([0]);for(let e=1;e<=r+1;e++)for(let j=0;j<P;j++){let b=0;for(let l=0;l<q;l++)if((((X[l]-e)&(P-1))&j)===j)b|=1<<l;one.add(b);}
const two=new Set(one),Q=[...one];for(let i=0;i<Q.length;i++)for(let j=0;j<i;j++)two.add(Q[i]^Q[j]);
const cost=x=>x===0?0:one.has(x)?1:two.has(x)?2:3;
let u=5*M,at=null; const out=[new Uint32Array(M),new Uint32Array(M)];
for(let s=0;s<P;s++)for(let w=0;w<=M;w++){
 out[0].fill(0);out[1].fill(0);
 for(let l=0;l<q;l++){const y=(s-X[l]+P)%P,off=1+Math.floor((s-y-1)/P);
  if(Math.floor((s-y-r-1)/P)!==off-1)throw Error("borrow");
  for(let f=0;f<2;f++){const col=C[y][w+off+f*M];
   for(let j=0;j<col.length;j++)for(let b=col[j];b;b&=b-1)out[f][32*j+31-Math.clz32(b&-b)]|=1<<l;}
 }
 let c=0;for(let j=0;j<M&&c<u;j++){const a=out[0][j],b=out[1][j];c+=Math.ceil((cost(a)+cost(b)+cost(a^b))/2);}
 if(c<u){u=c;at=[s,w];}
}
return {P,M,r,q,N,u,at,toll:u-r-1,one:one.size,two:two.size};
}
const z=gate(64,256,31,30);
if(z.u!==1277||z.N!==49216||z.at.join()!=="1,246")throw Error(JSON.stringify(z));
console.log(z);

const z2=gate(64,512,31,30);
if(z2.u!==2555||z2.N!==98368||z2.at.join()!=="20,330")throw Error(JSON.stringify(z2));
console.log(z2);
