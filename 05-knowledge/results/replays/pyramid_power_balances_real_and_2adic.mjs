// Exact regression for the consecutive-power theorem, plus nonconsecutive examples.
const pow=(x,p)=>BigInt(x)**BigInt(p);
function defect(n,p,c,s=1){let r=pow(c,p);for(let i=1;i<=n;i++)r+=pow(c-s*i,p)-pow(c+s*i,p);return r;}
function valuation(v){if(v<0n)v=-v;if(!v)throw Error("unexpected zero");let t=0;while(!(v&1n)){t++;v>>=1n;}return t;}
let low=0,high=0,towers=0;
for(let n=1;n<=32;n++){
 const u=n*(n+1),a=valuation(BigInt(u));
 for(const p of [1,2]){if(defect(n,p,p*u)!==0n)throw Error("tower");towers++;}
 for(let p=3;p<=112;p++){
  if(p*p<=12*u){if(defect(n,p,12*p*u+p-3,12)>=0n||defect(n,p,12*p*u+p-2,12)<=0n)throw Error("bracket");low++;}
  else for(const c of [2,4,6,8,p*u,p*u+2]){
   const b=valuation(BigInt(p)),t=valuation(BigInt(c));
   if(p%2){if(p*t<=2*a-1||valuation(defect(n,p,c))!==2*a-1)throw Error("odd obstruction");}
   else if((p-1)*t<=b+2*a-1||valuation(defect(n,p,c)/BigInt(c))!==b+2*a-1)throw Error("even obstruction");
   high++;
  }
 }
}
function* choose(n,k,h=1,p=[]){if(!k){yield p;return;}for(let i=h;i<=n-k+1;i++)yield* choose(n,k-1,i+1,[...p,i]);}
function example(k,N){
 const a=new Map();
 for(const x of choose(N,k-1)){
  const s=x.reduce((t,v)=>t+pow(v,k),0n);
  const b=a.get(s)||[];b.push(x);a.set(s,b);
 }
 for(const x of choose(N,k)){
  const s=x.reduce((t,v)=>t+pow(v,k),0n);
  for(const y of a.get(s)||[])if(y.every(v=>!x.includes(v)))return {k,x,y,s:s.toString()};
 }
}
console.log({low,high,towers,examples:[example(3,25),example(4,65)]});
