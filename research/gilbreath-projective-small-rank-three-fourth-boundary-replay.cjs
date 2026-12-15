// Exact fresh-label game at rank three, target distance q+3; F3 and F4.
function game(q,e,s,k) {
  const mul=q===4?(a,b)=>{let z=0;for(;b;b>>=1){if(b&1)z^=a;a<<=1;if(a&4)a^=7;}return z;}:(a,b)=>a*b%q;
  const add=q===4?(a,b)=>a^b:(a,b)=>(a+b)%q;
  const P=[],V=[];
  for(let i=0;i<q**3;i++){const x=[i%q,Math.floor(i/q)%q,Math.floor(i/(q*q))];V.push(x);if(x.find(Boolean)===1)P.push(x);}
  const pc=x=>{let r=0;for(;x;x&=x-1)r++;return r;};
  const F=(1n<<BigInt(V.length))-1n,N=F^1n,M=(1<<P.length)-1;
  const id=a=>a[0]+q*a[1]+q*q*a[2];
  const Q=P.map(a=>{const T=Array(q).fill(0n);V.forEach((x,j)=>T[a.reduce((z,b,i)=>add(z,mul(b,x[i])),0)]|=1n<<BigInt(j));return T;});
  const support=V.map((_,i)=>Q.reduce((z,x,j)=>z|((x[0]>>BigInt(i)&1n)?0:1<<j),0));
  const spanAdd=(S,a)=>{let T=S;for(let i=0;i<V.length;i++)if(S>>BigInt(i)&1n)for(let t=1;t<q;t++)
    T|=1n<<BigInt(id(V[i].map((z,j)=>add(z,mul(t,a[j])))));return T;};
  const at=new Map(V.map((_,i)=>[1n<<BigInt(i),i])), memo=new Map;
  function win(U,s,k,A,M,nz){
   const zr=U.findIndex(x=>x&1n),dw=U.findIndex(x=>x&N);
   if(zr<0||dw<0)return true;
   k=Math.min(k,pc(M));
   if(k<=s+2*e-zr-dw)return false;
   // If complete remaining truth strings can be coupled, no sub-menu can work.
   for(let j=0;j<=e;j++)for(let B=U[j]&N;B;B&=B-1n)
    if(pc(support[at.get(B&-B)]&M)<=s+2*e-zr-j)return false;
   const key=[...U,s,k,M].join();
   if(memo.has(key))return memo.get(key);
   let outside=false;
   for(let i=0;i<P.length;i++)if(M>>i&1){
    const within=!!(A>>BigInt(id(P[i]))&1n);
    // Stabilizer fixing the old covector span pointwise is transitive outside it.
    if(!within){if(outside)continue;outside=true;}
    const T=within?A:spanAdd(A,P[i]), R=M^(1<<i);
    if(s&&!win(U,s-1,k-1,T,R,nz))continue;
    const B=Q[i];let good=true;
    // When all observed scalars were zero, nonzero replies are equivalent by scaling.
    for(let c=0;c<(nz?q:2);c++){
     const z=B[c];
     if(!win(U.map((a,j)=>(a&z)|(j?(U[j-1]&(F^z)):0n)),s,k-1,T,R,nz||!!c)){
       good=false;break;
     }
    }
    if(good){memo.set(key,true);return true;}
   }
   memo.set(key,false);return false;
  }
  const U=Array(e+1).fill(0n);U[0]=F;
  return win(U,s,k,1n,M,false);
}
for(const [q,e,s,depth] of [[3,2,1,9],[4,2,2,10],[4,3,0,10]]) {
  if(game(q,e,s,depth-1)||!game(q,e,s,depth))throw Error([q,e,s,depth]);
  console.log({q,e,s,depth});
}
