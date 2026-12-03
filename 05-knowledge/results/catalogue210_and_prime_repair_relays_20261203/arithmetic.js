// Exact supplementary arithmetic.
const ck=(x,m)=>{if(!x)throw Error(m)}, mod=(x,p)=>(x%p+p)%p, prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
function chitab(p){let c=Array(p).fill(-1);c[0]=0;for(let j=1;j<p;j++)c[mod(j*j,p)]=1;return c;}
function lev11(p){let c=chitab(p),s=0;for(let x=0;x<p;x++)s+=c[mod(x*x*x-4*x*x+16,p)];return p+1+s;}
const hits=[];for(let p=2;p<300;p++)if(p!==11&&prime(p)&&(p+1-210)**2<=4*p&&lev11(p)===210)hits.push(p);
ck(String(hits)==="227,233"&&lev11(113)===105&&lev11(313)===315,"level-11 reductions");
const inv=(x,p)=>{for(let j=1;j<p;j++)if(mod(x*j,p)===1)return j;throw Error("nonunit")};
function add(A,B,p){if(!A)return B;if(!B)return A;let [x,y]=A,[X,Y]=B;if(x===X&&mod(y+Y,p)===0)return null;
 let m=x===X?mod((3*x*x-8*x)*inv(2*y,p),p):mod((Y-y)*inv(X-x,p),p),u=mod(m*m+4-x-X,p);return [u,mod(m*(x-u)-y,p)];}
function mul(A,n,p){let B=null;while(n){if(n&1)B=add(A,B,p);n>>=1;A=add(A,A,p);}return B;}
let gen=null;for(let x=0;x<313&&!gen;x++)for(let y=0;y<313;y++)if(mod(y*y-x*x*x+4*x*x-16,313)===0&&[3,5,7].every(q=>mul([x,y],315/q,313))&&!mul([x,y],315,313)){gen=[x,y];break;}
ck(gen!==null,"cyclic 315");
const cf=Array(14).fill(0);cf[1]=1;for(let d=1;d<14;d++)for(let k=0;k<(d%11?2:4);k++)for(let n=13;n>=d;n--)cf[n]-=cf[n-d];
ck(String([2,3,4,5,7,11,13].map(n=>cf[n]))==="-2,-1,2,1,-2,1,4","level-11 eta jets");
const f=t=>[6*t-1,6*t+1,3*t*t-4,3*t*t-2,3*t*t+2,3*t*t+4];
ck(String(Array.from({length:70},(_,i)=>i).filter(t=>t%2&&f(t).every(z=>z%5&&z%7)))==="25,35,45","first prime wheel");
for(let q=5;q<=500;q++)if(prime(q)){let c=chitab(q);
 let nu=Array.from({length:q},(_,t)=>t).filter(t=>f(t).some(z=>z%q===0)).length;
 ck(nu===6+(1+c[q-1])*(c[3%q]+c[6%q])-2*[5,7,23,47].includes(q)&&nu<q,"local polynomial root count");
}
ck(f(25).every(prime),"six prime rows");
const q=425145794387n, m=x=>(x%q+q)%q;
const times=([a,b],[c,d])=>[m(a*c+b*d),m(a*d+b*c+b*d)];
function power(a,n){let r=[1n,0n];while(n){if(n&1n)r=times(r,a);a=times(a,a);n>>=1n;}return r;}
const e=(q+1n)/7n,u=power([1n,1n],e),uu=times(u,u);
ck(String(u)==="368507460669,52533481770","golden local failure");
for(const [x,y] of [[4n,5n],[71n,16n]]){let a=[x-y,2n*y],b=[x+y,-2n*y];ck(String(power(times(a,power(b,q*q-2n)),e))===String(uu),"row coefficient two");}
const h=t=>t*t*t-8*t*t+5*t+1;ck(h(5294)===148147767167&&h(7522)===Number(q)&&prime(h(5294))&&prime(Number(q)),"cubic cusp factorizations");
function neighbor(D){let out=[];for(let u=1;u*u<=D;u++)if(D%u===0){const v=D/u;if((u+v)%2)continue;const x=(v-u)/2,y=(u+v)/2,z=Math.sqrt(y*y+D);if(x*x>3&&Number.isInteger(z))out.push([x*x-3,x,y,z]);}return out;}
ck(String(neighbor(15600))==="82366,287,313,337","area 39 square-sum leaf");
console.log("Level-11 C210 primes, six-prime wheel, septic row and E39 anchor: PASS; C315 generator",gen);
const E39=(d,p)=>{const C=chitab(p);let s=0;for(let x=0;x<p;x++)s+=C[mod(x*x*x-d*d*x,p)];return p+1+s;};
ck([E39(210,29),E39(39,29),E39(2310,29)].join()==="40,20,20","area twist trace");
const genS=(a)=>a.length?a.flatMap((x,i)=>genS(a.filter((_,j)=>i!==j)).map(v=>[x,...v])):[[]];
const V=[0,1,2,3,4],edges=V.flatMap(i=>V.filter(j=>j>i).map(j=>[i,j]));
const pm=G=>G.map(p=>edges.map(([i,j])=>edges.findIndex(([a,b])=>a===Math.min(p[i],p[j])&&b===Math.max(p[i],p[j]))));
const S=genS(V),G=[1,2,3,4].flatMap(a=>V.map(b=>V.map(x=>(a*x+b)%5)));
function hist(group){
 const g=pm(group),todo=new Set();for(let n=0;n<1024;n++)if(n.toString(2).replaceAll("0","").length===4)todo.add(n);let out=[];
 for(const s of todo){let o=new Set(g.map(v=>v.reduce((z,e,i)=>z|((s>>i&1)<<e),0)));out.push(o.size);for(let t of o)todo.delete(t);}return out.sort((a,b)=>a-b).join();
}
ck(hist(S)==="5,10,15,60,60,60"&&hist(G)==="5,5,10,10,10,10,20,20,20,20,20,20,20,20","210 four-edge orbits");
const primes=[2,3,5,7],g=t=>{let d=primes.filter(p=>!(t%p)),i=d.reduce((m,p)=>m*(p+1)/p,t);let e2=d.some(p=>p%4===3)?0:2**d.filter(p=>p!==2).length,e3=d.some(p=>p%3===2)?0:2**d.filter(p=>p!==3).length;return Math.round(1+i/12-e2/4-e3/3-2**d.length/2);};
let ds=Array.from({length:210},(_,i)=>i+1).filter(d=>!(210%d)),nw={};for(let n of ds)nw[n]=g(n)-ds.filter(d=>d<n&&!(n%d)).reduce((s,d)=>s+nw[d]*2**primes.filter(p=>!((n/d)%p)).length,0);
ck(g(105)===13&&g(210)===41&&nw[210]===5,"modular genera and full new dimension");
console.log("Area twists, 210 subset orbits, and the level-210 dimensions: PASS");
