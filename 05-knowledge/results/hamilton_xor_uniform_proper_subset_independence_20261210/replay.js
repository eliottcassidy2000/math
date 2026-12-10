function check(h,m){
 const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
 const choose=(n,k)=>{let t=1n;for(let j=1;j<=k;j++)t=t*BigInt(n-j+1)/BigInt(j);return t};
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const Q=Array.from({length:1<<h},(_,x)=>x).filter(x=>pop(x)===h/2);
 const N=BigInt(Q.length), B=2*m, K=1n<<BigInt(h-1);
 const D=Array.from({length:h+1},(_,w)=>w%2===0?choose(w,w/2)*choose(h-w,(h-w)/2)*K:1n);
 const L=D.reduce((a,b)=>a/gcd(a,b)*b,1n);
 const err=D.map(d=>L-N*N*(L/d));
 const scale=L**BigInt(m), totals=Array(1<<h).fill(0n);
 const margins=Array.from({length:B},()=>new Map());
 let tested=0;
 function scan(xs,word,prod){
  if(xs.length===B){
    const d=scale-prod;
    if(d<0n)throw Error("negative");
    totals[word]+=d;
    for(let i=0;i<B;i++){
      const key=xs.filter((x,j)=>i!==j).join(",");
      margins[i].set(key,(margins[i].get(key)||0n)+d);
    }
    tested++;return;
  }
  for(const x of Q)scan([...xs,x],word^x,xs.length%2?prod*err[pop(x^xs.at(-1))]:prod);
 }
 scan([],0,1n);
 for(let w=0;w<1<<h;w++)if(totals[w]!== (pop(w)%2===0?scale*N**BigInt(B)/K:0n))throw Error("XOR "+w);
 for(const M of margins)for(const s of M.values())if(s!==N*scale)throw Error("marginal");
 return tested;
}
console.log([[4,2],[6,2],[4,3]].map(([h,m])=>check(h,m)));
