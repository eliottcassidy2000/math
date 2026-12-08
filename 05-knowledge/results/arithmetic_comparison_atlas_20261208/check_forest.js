// Independent finite check of REPUNIT-FOREST.md, no prime table needed.
const N=1599;
function gcd(a,b){return b?gcd(b,a%b):a}
function factor(n){
  const f=[];
  for(let p=2;p*p<=n;p++){
    if(n%p)continue;
    let P=1;
    while(n%p===0){n/=p;P*=p}
    f.push([p,P])
  }
  if(n>1)f.push([n,n]);
  return f
}
function phi(n){return Array.from({length:n},(_,i)=>i+1).filter(i=>gcd(i,n)===1).length}
const fac=Array.from({length:N},(_,n)=>factor(n));
let total=0,forks=[];
for(let c=2;c<=N;c++){
  const expected=new Map(), observed=new Map();
  for(const [p,P] of fac[c-1]){
    let s=1,d=1;
    while(s<c){s=s*P+1;d++}
    if(s===c)expected.set(p,phi(d))
  }
  const adj=new Map(),parent=new Map();
  const root=(t)=>{while(parent.has(t))t=parent.get(t);return t};
  for(let a=1;a<c;a++){
    if(gcd(a,c)!==1)continue;
    for(const [p,P] of fac[c-a]){
      const b=c-(c-a)/P;
      if(b%a!==0||b<=a)continue;
      let m=b/a;
      while(m%p===0)m/=p;
      if(m!==1)continue;
      if(root(a)===root(b))throw Error("cycle");
      parent.set(root(a),root(b));
      for(const [x,y] of [[a,b],[b,a]]){
        if(!adj.has(x))adj.set(x,[]);
        adj.get(x).push([y,p]);
      }
      observed.set(p,1+(observed.get(p)||0));total++;
    }
  }
  if(expected.size!==observed.size||[...expected].some(([p,x])=>observed.get(p)!==x))throw Error("wrong inventory");
  const colors=new Map();
  for(const [x,L] of adj){
    if(L.length>1)forks.push([x,c,L]);
    for(const [y,p] of L)if(x<y){
      const R=root(x);if(!colors.has(R))colors.set(R,new Set());
      if(colors.get(R).has(p))throw Error("reused color");
      colors.get(R).add(p);
    }
  }
}
console.log({total,forks});
