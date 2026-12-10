function sample(p,a,t,n){
  const m=x=>(x%p+p)%p;
  const U=new Int32Array(p),V=new Int32Array(p),sq=new Uint8Array(p);
  for(let x=0;x<p;x++){U[m(x**3-x)]++;V[m(x**3-12*x)]++;sq[m(x*x)]=1;}
  const B=t=>{const f=m(1-243*t*t),g=m(1-27*t*t);
    return f&&g?2*(U[m(6*t)]-1)+(sq[f]?1:-1)*(V[m(20-972*t*t)]-1):null;};
  const word=Array.from({length:n},(_,j)=>B(m(t-2*a*j)));
  let starts=0, minus=0;
  for(let t=0;t<p;t++){
    const W=Array.from({length:n},(_,j)=>B(m(t-2*a*j)));
    if(W.filter((_,j)=>j%3!==2).every(x=>x===6||x===-3)){
      if(W.some((x,j)=>j%3===2&&x!==0))throw Error("unforced puncture");
      starts++;
      if(W.filter((_,j)=>j%3!==2).every(x=>x===-3))minus++;
    }
  }
  return {p,word,starts,minus};
}
const a=sample(10007,3761,1033,5),b=sample(65519,359,10356,8);
if(a.starts!==12||a.minus!==4||a.word.join()!=[-3,-3,0,-3,-3].join())throw Error("first witness");
if(b.starts!==4||b.word.join()!=[-3,6,0,-3,-3,0,-3,-3].join())throw Error("second witness");
console.log(a,b);
