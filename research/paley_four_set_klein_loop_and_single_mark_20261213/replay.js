// Replay for odd finite fields given by an irreducible polynomial, low coefficient first.
function check(p,f,expected){
 const r=f.length,q=p**r,mod=x=>(x%p+p)%p;
 const vec=a=>Array.from({length:r},(_,i)=>Math.floor(a/p**i)%p), pack=a=>a.reduceRight((v,b)=>v*p+b,0);
 const add=(a,b)=>pack(vec(a).map((c,i)=>mod(c+vec(b)[i])));
 const neg=a=>pack(vec(a).map(c=>mod(-c)));
 const sub=(a,b)=>add(a,neg(b));
 function mul(a,b){const A=vec(a),B=vec(b),C=Array(2*r-1).fill(0);
  for(let i=0;i<r;i++)for(let j=0;j<r;j++)C[i+j]=mod(C[i+j]+A[i]*B[j]);
  for(let j=2*r-2;j>=r;j--)for(let i=0;i<r;i++)C[j-r+i]=mod(C[j-r+i]-C[j]*f[i]);
  return pack(C.slice(0,r));
 }
 function pow(x,k){let y=1;while(k){if(k%2)y=mul(y,x);x=mul(x,x);k=Math.floor(k/2)}return y}
 const inv=x=>{if(!x)throw Error("zero");return pow(x,q-2)};
 const sign=x=>x===0?0:pow(x,(q-1)/2)===1?1:-1;
 const cyclic=x=>inv(sub(1,x)), inf=q, P=x=>x===inf?[1,0]:[x,1];
 const edge=(x,y)=>{const [a,b]=P(x),[c,d]=P(y);return sign(sub(mul(a,d),mul(b,c)))};
 const loop=(L)=>L.reduce((s,x,i)=>s*edge(x,L[(i+1)%L.length]),1);
 let G=0,K=0,B=0;
 for(let x=2;x<q;x++){
  let s=x,t=0;do{s=pow(s,p);t++;if(t>r)throw Error("not a field")}while(s!==x);
  if(t!==r)continue;G++;
  const u=cyclic(x),v=cyclic(u), w=pow(x,p**Math.floor(r/3));
  const bad=r%3===0&&(w===u||w===v);
  const V=sign(x)===-1&&sign(sub(1,x))===-1;
  const L=[[inf,0,1,x],[inf,1,0,x],[inf,0,x,1]].map(loop);
  if(L[0]!==sign(sub(1,x))||L[1]!==sign(x)||L[2]!==-L[0]*L[1]||V!==L.every(s=>s===-1))throw Error("loop");
  if(bad&&!V)throw Error("bad outside V4");
  K+=V;B+=bad;
 }
 if(K*4!==G||JSON.stringify([G,K,B])!==JSON.stringify(expected))throw Error(JSON.stringify([p,r,G,K,B]));
 console.log(p,r,G,K,B);
}
check(3,[2,2,0],[24,6,6]); // x^3-x-1
check(7,[5,0,0],[336,84,12]); // x^3-2
check(3,[1,2,0,0,0],[240,60,0]); // x^5 - x +1
