// node replay.cjs [limit]; tests the odd-order classification and certificate
const lim=+(process.argv[2]||5000);
function need(x,s){if(!x)throw Error(s)}
function pow(a,n,p){let x=1;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)x=x*a%p;return x}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function factors(n){let a=[];for(let p=2;p*p<=n;p++)if(n%p===0){let k=0;while(n%p===0)n/=p,k++;a.push([p,k])}if(n>1)a.push([n,1]);return a}
const cache=new Map();
function color(p){
 if(cache.has(p))return cache.get(p);
 const e=(p-1)/3;let w=0;for(let a=2;!w;a++){let z=pow(a,e,p);if(z!==1)w=z;}
 const table=Array.from({length:p},(_,x)=>{if(!x)return -1;let z=pow(x,e,p);return z===1?0:z===w?1:2});
 const seen=new Set(Array.from({length:p-2},(_,i)=>3*table[i+1]+table[i+2]));
 if(p>=19)need(seen.size===9,'Jacobi colors mod '+p);
 cache.set(p,table);return table;
}
let odd=0,perfect=0,mixedWithoutGood=0,triples=0;const examples=[];
for(let d=3;d<=lim;d+=2){
 const fac=factors(d);let h=1;for(let y=2;y!==1;y=2*y%d)h++;
 if(h%2===0)continue;odd++;
 const Q=new Int32Array(d).fill(-1);let m=0;
 for(let u=1;u<d;u++)if(Q[u]===-1&&gcd(u,d)===1){let v=u;do{Q[v]=m;v=2*v%d}while(v!==u);m++}
 const p=fac.map(t=>t[0]).filter(z=>z%3===1);
 let c=null;
 for(let mask=1;mask<3**p.length;mask++){
  const v=p.map((_,i)=>Math.floor(mask/3**i)%3);
  if(v.reduce((s,b,i)=>s+b*color(p[i])[2],0)%3===0){c=v;break;}
 }
 need((m%3===0)===!!c,'quotient test at '+d);
 if(!c)continue;perfect++;
 const col=u=>p.reduce((s,z,i)=>s+c[i]*color(z)[u%z],0)%3;
 let x=0;for(let u=1;u+1<d;u++)if(Q[u]>=0&&Q[u+1]>=0&&col(u)===1&&col(u+1)===2){x=u;break;}
 need(x>0,'missing Schur witness at '+d);
 const covered=new Set(), ker=new Set();
 for(let u=1;u<d;u++)if(Q[u]>=0&&col(u)===0&&!ker.has(Q[u])){
  ker.add(Q[u]);const tr=[u,u*x%d,u*(x+1)%d];
  need((tr[0]+tr[1])%d===tr[2],'Schur identity');
  for(const t of tr){need(Q[t]>=0&&!covered.has(Q[t]),'overlap');covered.add(Q[t]);}
  triples++;
 }
 need(covered.size===m,'not perfect');
 if(fac.length===1&&fac[0][1]===1&&h%3===0)examples.push([d,h,x,m]);
 if(fac.length>1&&!p.some(z=>color(z)[2]===0))mixedWithoutGood++;
}
console.log(JSON.stringify({lim,odd,perfect,mixedWithoutGood,triples,examples:examples.slice(0,8)}));
