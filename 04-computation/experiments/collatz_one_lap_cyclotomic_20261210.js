function comps(n){
  const C=Array.from({length:n+1},()=>[]);
  for(let m=0;m<1<<(n-1);m++){
    let a=[],q=1;for(let i=0;i<n-1;i++)if(m>>i&1){a.push(q);q=1}else q++;
    a.push(q);C[a.length].push(a);
  }
  return C;
}
function trim(a){while(a.length&&!a.at(-1))a.pop();return a}
function divRem(a,b){
  a=[...a];const q=Array(Math.max(0,a.length-b.length+1)).fill(0);
  for(let j=a.length-1;j>=b.length-1;j--){
    const k=j-b.length+1;
    q[k]=a[j];for(let i=0;i<b.length;i++)a[k+i]-=q[k]*b[i];
  }
  return [trim(q),trim(a)];
}
const polys=[null];
function phi(n){
  if(polys[n])return polys[n];let h=Array(n+1).fill(0);h[0]=-1;h[n]=1;
  for(let d=1;d<n;d++)if(n%d===0){const [q,r]=divRem(h,phi(d));if(r.length)throw Error('division');h=q}
  return polys[n]=h;
}
function find(n){
  const C=comps(n), h=phi(n);let count=0,pass=0,seed=null;
  for(let s=1;s<=n;s++)for(let a of C[s])for(let b of C[s]){
    count++;
    let G=new Map,x=0,y=0;
    function push(sign){const d=x-y;if(!G.has(d))G.set(d,Array(n).fill(0));G.get(d)[y]+=sign;}
    for(let i=0;i<s;i++){push(1);x+=a[i];push(-1);y+=b[i];}
    if(![...G.values()].every(S=>divRem(S,h)[1].length===0))continue;
    pass++;
    if(Array.from({length:s-1},(_,i)=>i+1).every(j=>s%j!==0||a.some((x,i)=>x!==a[i%j]||b[i]!==b[i%j]))){
      if(!seed)seed={a,b,G:[...G.entries()].map(([d,z])=>[d,trim(z)])};
    }
  }
  return {n,count,pass,seed};
}

const wanted={2:1,3:1,4:2,5:1,6:7,7:1,8:20,9:6,10:71,12:288};
const out=[2,3,4,5,6,7,8,9,10,12].map(find);
for(const v of out)if(v.pass!==wanted[v.n]||!!v.seed!==(v.n===12))throw Error(JSON.stringify(v));
const z=out.at(-1).seed, qs=z.G.map(([h,c])=>[h,divRem(c,phi(12))[0]]);
const common=[1,2,3,4,6,12].filter(i=>z.G.every(([h,c])=>!divRem(c,phi(i))[1].length));
if(common.join()!=="12"||z.a.length!==9)throw Error("seed mismatch");
console.log(JSON.stringify({summary:out.map(({n,count,pass})=>[n,count,pass]),seed:z,quotients:qs,common}));

function laneCheck(a,b){
  const n=a*b,G=new Map,P0=[4,1,1,2],P1=[4,2,1,1],Q0=[1,1,2,1],Q1=[2,1,1,1];
  const N=8*n,W=[];
  for(let i=0;i<n;i++)W.push(...(i%a===0?P1:P0),...(i%b===0?Q1:Q0));
  for(let i=1;i<N;i++)if(N%i===0&&W.every((x,j)=>x===W[j%i]))throw Error("short power");
  let x=0,y=0;
  for(let i=0;i<N;i++){
    const h=5*x-8*y,j=Math.floor(y/5);
    if(!G.has(h))G.set(h,Array(n).fill(0));G.get(h)[j]+=i%2?-1:1;
    if(i%2)y+=W[i];else x+=W[i];
  }
  if(x!==8*n||y!==5*n)throw Error("total");
  for(let d=1;d<=n;d++)if(n%d===0){
    const got=[...G.values()].every(g=>!divRem(g,phi(d))[1].length);
    if(got!==(a%d!==0&&b%d!==0))throw Error(JSON.stringify({a,b,d,got}));
  }
  return {a,b,degree:(a-1)*(b-1)};
}
console.log(JSON.stringify([laneCheck(2,3),laneCheck(3,4),laneCheck(4,9),laneCheck(5,7)]));
