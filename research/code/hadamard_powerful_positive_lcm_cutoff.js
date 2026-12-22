function factor(n){let ps=[];for(let p=2;p*p<=n;p++)if(n%p===0){ps.push(p);while(n%p===0)n/=p}if(n>1)ps.push(n);return ps}
function prime(x){if(x<2)return false;for(let i=2;i*i<=x;i++)if(x%i===0)return false;return true}
function mod(a,m){return (a%m+m)%m}
function w(p,a,r){return a<r?1:p**(a*(r-1)/r)}
function chi(p,a,r){return a===0?1:w(p,a,r)-w(p,a-1,r)}
function valuation(x,p){let t=0;while(x%p===0){x/=p;t++}return t}
function verify(offsets,orders,z,M,Y){
 let ps=new Set();for(let p=2;p<=z;p++)if(prime(p))ps.add(p);for(let i=0;i<offsets.length;i++)for(let j=0;j<i;j++)for(let p of factor(Math.abs(offsets[i]-offsets[j])))ps.add(p);
 let bank=[{m:1,a:0,w:1}],n=offsets.length;
 for(let p of ps){let K=0;while(p**(K+1)<=M)K++;let local=[];
 function dfs(a){if(a.length<n){for(let i=0;i<=K;i++)if(chi(p,i,orders[a.length])>0)dfs([...a,i]);return}let A=Math.max(...a),m=p**A,k=a.indexOf(A),b=mod(-offsets[k],m);if(a.some((t,i)=>mod(b+offsets[i],p**t)!==0))return;let w=a.reduce((z,t,i)=>z*chi(p,t,orders[i]),1);local.push({m,a:b,w})}
 dfs([]);let next=[];for(let x of bank)for(let y of local){let m=x.m*y.m;if(m>M)continue;let a=x.a;while(a%y.m!==y.a)a+=x.m;next.push({m,a,w:x.w*y.w});}bank=next;
 }
 let H=0,F=0,rows=Array(Y).fill(0),raw=0;
 for(let b of bank){let a=b.a||b.m,ct=a>Y?0:1+Math.floor((Y-a)/b.m);H+=b.w/b.m;F+=b.w*ct/Y;for(let x=a;x<=Y;x+=b.m)rows[x-1]+=b.w;}
 for(let x=1;x<=Y;x++){let g=1;for(let p of ps)for(let i=0;i<n;i++)g*=w(p,valuation(x+offsets[i],p),orders[i]);if(rows[x-1]>g*(1+1e-10))throw Error("not lower");raw+=g;}
 if(Math.abs(rows.reduce((x,y)=>x+y,0)/Y-F)>1e-7*Math.max(1,F)||Math.abs(F-H)>M/Y*H+1e-8)throw Error("transfer");return {terms:bank.length,H,F,raw:raw/Y};
}
let count=0,terms=0;for(let [a,r] of [[[0,9,25],[2,3,2]],[[0,16,32],[2,2,2]],[[0,25,50,75],[2,3,4,2]],[[0,49],[4,2]]])for(let M of [10,25,50,125,250,500])for(let Y of [53,127,503]){let z=verify(a,r,5,M,Y);count++;terms+=z.terms}
console.log({count,terms,example:verify([0,9,25],[2,3,2],5,125,503)});