// Exact finite controls for POLYNOMIAL-SPLICE.md. Run with Node.js.
function check(b,m) { if(!b) throw Error(m) }
function gcd(a,b){return b?gcd(b,a%b):a}
function mod(a,q){return (a%q+q)%q}
function ratios(A){let c=new Map();for(let i=0;i<A.length;i++)for(let j=i;j<A.length;j++){
  let s=A[i]+A[j];c.set(s,1+(c.get(s)||0))
}return c}
function greedy(g,m){
  let A=[];
  for(let t=1;A.length<m;t++){if([...ratios([...A,t]).values()].every(v=>v<=g))A.push(t)}
  return A
}
function evalf(x,cs,q){let y=1;for(let i=cs.length-1;i>=0;i--)y=(y*x+cs[i])%q;return y}
function sample(q,cs){return Array.from({length:q},(_,x)=>4*q*q+x+2*q*evalf(x,cs,q))}
let seed=19840711;
function next(q){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%q}
for(const [q,k,m] of [[7,2,3],[31,2,5],[31,3,8],[37,4,12],[61,5,16]]){
  const d=k+k%2, A=greedy(k-1,m);
  check(A.at(-1)<=q*q,"prefix too long");
  let best=null;
  for(let t=0;t<80;t++){
    const cs=Array.from({length:d},()=>next(q));const B=sample(q,cs);
    check([...ratios(B).values()].every(v=>v<=d/2),"new/new cap");
    const R=new Map();
    for(const a of A)for(const b of B){const s=a+b;if(!R.has(s))R.set(s,[]);R.get(s).push(b)}
    const banned=new Set();
    for(const L of R.values()) for(let i=k-1;i<L.length;i++)banned.add(L[i]);
    const T=B.filter(b=>!banned.has(b));if(best===null||best.T.length<T.length)best={T,cs};
  }
  check(best.T.length>=q/2,"large appendage failed");
  check([...ratios(A.concat(best.T)).values()].every(v=>v<k),"full splice cap");
  console.log({q,k,A,coefficients:best.cs,kept:best.T.length});
}
{
  const q=7,d=4,xs=[1,3,6],ys=[5,2,3];let n=0;
  for(let a=0;a<q;a++)for(let b=0;b<q;b++)for(let c=0;c<q;c++)for(let e=0;e<q;e++){
    if(xs.every((x,i)=>evalf(x,[a,b,c,e],q)===ys[i]))n++
  }
  check(n===q**(d-xs.length),"exact rank probability");
}
for(const q of [5,7,11,23]){
 let ng=0, nb=0;
 for(let x=0;x<q;x++){
   const y=mod(-x,q); if(mod(x*x+y*y,q)===0)ng++;
   if(mod(x*x-y*y,q)===0)nb++;
 }
 check(ng===1 && nb===q,"signed leading coefficients");
}
