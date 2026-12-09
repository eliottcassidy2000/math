
function ok(x){if(!x)throw Error("certificate failed");}
function mod(n,m){return ((n%m)+m)%m;}
function pow(a,n,m){let z=1n;while(n){if(n&1n)z=z*a%m;a=a*a%m;n>>=1n;}return z;}
function sqr(n){if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){const c=(a+n/a)/2n;if(c>=a)return a;a=c;}}
function gcd(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a;}
function cornacchia(p,M){let x=p,y=mod(M,p);while(y*y>p){[x,y]=[y,x%y];}const b=sqr(p-y*y);ok(y*y+b*b===p&&b>0n);return [y,b];}
function address(u,v){
 const trail=[];
 function tag(k,r){if(trail.length&&trail.at(-1)[0]===k)trail.at(-1)[1]+=r;else trail.push([k,r]);}
 while(u!==2n||v!==1n){
  ok(u>v&&v>0n);
  if(u<2n*v){
   const d=u-v,r=(v-1n)/d;ok(r>0n);
   u-=r*d;v-=r*d;tag('A',r);
  } else if(u<3n*v){
   [u,v]=[v,u-2n*v];tag('B',1n);
  } else {
   const r=(u-v-1n)/(2n*v);ok(r>0n);
   u-=2n*r*v;tag('C',r);
  }
 }
 return trail.reverse();
}
function replay(seq){
 let u=2n,v=1n;
 for(const [k,r] of seq){
  if(k==='A'){const d=u-v;u+=r*d;v+=r*d;}
  if(k==='B')for(let i=0n;i<r;i++)[u,v]=[2n*u+v,u];
  if(k==='C')u+=2n*r*v;
 }
 return [u,v];
}
function fromFactor(n,p){
 const M=1n<<(1n<<BigInt(n-1)),F=M*M+1n;
 ok(pow(2n,1n<<BigInt(n),p)===p-1n&&p<F);
 let [a,b]=cornacchia(p,M);
 if((a*M+b)%p!==0n)[a,b]=[b,a];
 ok((a*M+b)%p===0n&&(b*M-a)%p===0n);
 const c=(a*M+b)/p,d=(b*M-a)/p;
 ok(a*d-b*c===-1n&&a*c+b*d===M&&c>0n&&d>0n);
 const x=a*c-b*d,y=a*d+b*c;
 let [u,v]=[x<0n?-x:x,y].sort((l,r)=>l>r?-1:1);
 ok(u*u+v*v===F&&v>1n&&gcd(u,v)===1n);
 const q=address(u,v), depth=q.reduce((s,[c,i])=>s+i,0n);
 ok(replay(q)[0]===u&&replay(q)[1]===v);
 return {n,p:String(p),a:String(a),b:String(b),c:String(c),d:String(d),u:String(u),v:String(v),depth:String(depth),address:q.map(([c,t])=>c+String(t)).join(' ')};
}
const dat=[[5,641n],[6,274177n],[7,59649589127497217n],[8,1238926361552897n],[9,2424833n],[10,45592577n],[11,319489n],[12,114689n]];
const results=dat.map(([n,p])=>fromFactor(n,p));
function fence(ps,limit){
 const banks=ps.map(([q,m])=>[q,m,new Set(Array.from({length:q},(_,j)=>j*j%q))]);
 // For F_n with n>=6 and j=2a^2, all a<=40 meet the uniform square-spacing bound.
 const passed=[];
 for(let j=1;j<=limit;j++){
   if(!banks.every(([q,M,R])=>R.has(mod(2*M*j-j*j+1,q))))continue;
   const a=Math.floor(Math.sqrt(j/2));if(j===2*a*a&&a<=40)continue;
   passed.push(j);
 }
 return passed;
}
const stable=[[4096,0],[3,1],[5,1],[17,1],[257,1],[65537,1]];
const stable7=[...stable,[641,1]];
for(const [q,m] of stable){
 for(let n=6;n<=10;n++)ok(pow(2n,1n<<BigInt(n-1),BigInt(q))===BigInt(m));
}
for(let n=7;n<=10;n++)ok(pow(2n,1n<<BigInt(n-1),641n)===1n);
const a=fence(stable,2000),b=fence(stable7,2000);
const result={results,a:a.slice(0,20),b:b.slice(0,20)};

const staticSquares=stable.map(([q,M])=>[q,M,new Set(Array.from({length:q},(_,j)=>j*j%q))]);
const old=[[5,641n],[5,6700417n],[6,274177n],[6,67280421310721n],[7,59649589127497217n],[7,5704689200685129054721n],[8,1238926361552897n],[9,2424833n],[10,45592577n],[11,319489n]];
for(const [i,p] of old)ok(pow(2n,1n<<BigInt(i),p)===p-1n);
function jacobi(x,n){let s=1;x=mod(x,n);while(x){while(!(x&1n)){x>>=1n;const b=n%8n;if(b===3n||b===5n)s=-s;}[x,n]=[n,x];if(x%4n===3n&&n%4n===3n)s=-s;x%=n;}return n===1n?s:0;}
const minima=[];
for(let i=6;i<=13;i++){
 let first=null;
 for(let j=1;j<=1000000;j++){
  if(!staticSquares.every(([q,M,R])=>R.has(mod(2*M*j-j*j+1,q))))continue;
  const a=Math.floor(Math.sqrt(j/2));if(j===2*a*a&&BigInt(a)**3n<(1n<<(1n<<BigInt(i-2))))continue;
  const delta=BigInt(2-(j-1)**2);
  if(!old.filter(([r])=>r<=i-2).every(([,p])=>{return jacobi(delta,p)>=0;}))continue;
  first=j;break;
 }
 minima.push([i,first]);
}
result.minima=minima;
const p0=[25n,4n], w0=[6n,1n], w=[2556n,409n];
const dot=(u,v)=>u[0]*v[0]+u[1]*v[1], det=(u,v)=>u[0]*v[1]-u[1]*v[0];
ok(det(p0,w0)===1n&&w.every((x,i)=>x===w0[i]+102n*p0[i]));
ok(dot(p0,w)===65536n&&dot(p0,p0)===641n&&dot(w,w)===6700417n);
ok(results[0].depth==="116"&&results[1].depth==="128");
ok(JSON.stringify(minima)===JSON.stringify([[6,492],[7,492],[8,8672],[9,9392],[10,9392],[11,11772],[12,11772],[13,11772]]));

function oddPart(x){if(x<0n)x=-x;while(!(x&1n))x>>=1n;return x;}
function wholeNeighborJacobi(n,j){
 const x=BigInt(j), X=2n-(x-1n)**2n, Y=2n-(x+1n)**2n, d=oddPart(X),e=oddPart(Y);
 const v=pow(2n,1n<<BigInt(n-1),d), w=pow(2n,1n<<BigInt(n-1),e);
 return [(X<0n?-1:1)*(d%4n===3n?-1:1)*jacobi(v-1n,d),jacobi(w+1n,e)];
}
const refin=[];
for(let i=6;i<=13;i++){
 let first=null;
 const M=1n<<(1n<<BigInt(i-1));
 for(let j=1;j<=1000000;j++){
  if(!staticSquares.every(([q,m,R])=>R.has(mod(2*m*j-j*j+1,q))))continue;
  const a=Math.floor(Math.sqrt(j/2));if(j===2*a*a&&BigInt(a)**3n<(1n<<(1n<<BigInt(i-2))))continue;
  const delta=BigInt(2-(j-1)**2);
  if(!old.filter(([r])=>r<=i-2).every(([,p])=>jacobi(delta,p)>=0))continue;
  const pair=wholeNeighborJacobi(i,j), A=BigInt(j);
  ok(pair[0]===jacobi(2n*M*A-A*A+1n,M-1n)&&pair[1]===jacobi(2n*M*A-A*A+1n,M+1n));
  if(pair.some(x=>x<0))continue;
  first=j;break;
 }
 refin.push([i,first]);
}
result.refined=refin;

if(typeof console!=="undefined")console.log(JSON.stringify(result,null,2));
