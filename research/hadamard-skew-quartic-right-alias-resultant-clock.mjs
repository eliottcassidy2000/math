// Universal right-factor local alias certificate, with three exact clock families.
const mod=(a,p)=>(a%p+p)%p;
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a}
function inv(a,p){let [r,s]=[p,mod(a,p)],[u,v]=[0n,1n];while(s){let q=r/s;[r,s]=[s,r-q*s];[u,v]=[v,u-q*v]}if(r!==1n)throw Error('inverse');return mod(u,p)}
function factors(n){n=n<0n?-n:n;let r=[];for(let p=2n;p*p<=n;p+=p===2n?1n:2n)if(n%p===0n){r.push(p);while(n%p===0n)n/=p}if(n>1n)r.push(n);return r}
function ord(p){let v=2n%p,k=1;while(v!==1n){v=v*2n%p;k++}return k}
function values(a,b,x,t){let D=(a*x)**4n+a*(a*x)**3n+b*(a*x)**2n-a*(a*x)+1n;
 let f=t**3n+a*t*t+b*t-a;
 let qm=1n+a*x*t,qp=1n+a*x*(a*(b+t*(t+a))*x-t-a),G=3n+a*a*b*x*x-2n*a*a*x;
 if(qm*qp!==D+a**3n*x**3n*(f-a*x))throw Error('identity');
 return {D,f,qm,qp,G}}
let checks=0;
for(let r=1;r<=7;r++)for(let t=1n;t<40n;t+=2n)for(let k=0;k<=40;k++){
 let a=1n<<BigInt(r),x=1n<<BigInt(k);if(a*(x+1n)%t)continue;let b=a*(x+1n)/t-t*(t+a);if(b<7n)continue;
 let {f,qp,G}=values(a,b,x,t);if(f!==a*x)throw Error('alias');
 let A=2n*t**4n+a*t**3n+a*t-1n,B=t*(t+a)**3n-4n*a*(t+a)-8n;
 let g=gcd(qp,G);for(let p of factors(t*A*B)){while(g%p===0n)g/=p}if(g!==1n)throw Error('missing resultant prime');checks++;
}
const out=[];
for(let t of [1n,13n,109n]){
 let a=8n,M=3n*t,order=ord(M),allowed=[];
 for(let k=0,v=1n;k<order;k++,v=v*2n%M)if(a*(v+1n)%t===0n&&mod(a*(v+1n)/t-t*(t+a),3n)===1n)allowed.push(k);
 let A=2n*t**4n+a*t**3n+a*t-1n,B=t*(t+a)**3n-4n*a*(t+a)-8n;
 let rows=[];
 for(let p of [...new Set([...factors(t),...factors(A),...factors(B)])]){
   let m=t%p===0n?p*p:p,d=ord(m),hits=[];
   // t in this replay is 1 or prime. For general t use p^(1+v_p(t)).
   for(let i=0,v=1n;i<d;i++,v=v*2n%m){
     if(!allowed.some(k=>(k-i)%Number(gcd(BigInt(order),BigInt(d)))===0))continue;
     let b;
     if(t%p===0n){if((v+1n)%p)continue;b=mod(a*((v+1n)/p)*inv(t/p,p)-t*(t+a),p)}
     else b=mod(a*(v+1n)*inv(t,p)-t*(t+a),p);
     let q=mod(1n+a*v*(a*(b+t*(t+a))*v-t-a),p),G=mod(3n+a*a*b*v*v-2n*a*a*v,p);
     if(q===0n&&G===0n)hits.push(i);
   }
   rows.push({p:String(p),ord:d,hits})
 }
 out.push({t:String(t),order,allowed,rows});
}
if(JSON.stringify(out.map(o=>[o.t,o.order,o.allowed,o.rows.filter(r=>r.hits.length).map(r=>[r.p,r.ord,r.hits])]))!==JSON.stringify([["1",2,[0],[]],["13",12,[6],[["131",130,[44]],["10883",10882,[3316]]]],["109",36,[18],[]]]))throw Error('clock table');
console.log({checks,out});