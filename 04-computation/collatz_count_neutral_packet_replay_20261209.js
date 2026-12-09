'use strict';
function ok(f){if(!f)throw Error("certificate check failed");}
const T=x=>(x&1n)?(3n*x+1n)/2n:x/2n;
const pow=(a,b)=>a**BigInt(b);
function pop(w){return [...w].filter(b=>b===1).length;}
// Produce the unique representative and its affine image by adding one live source bit.
function read(w){
  let r=0n,s=0n,odd=0,j=0;
  for(const b of w){
    if(Number(s&1n)!==b){r+=pow(2n,j);s+=pow(3n,odd);}
    ok(Number(s&1n)===b);
    s=T(s);j++;odd+=b;
  }
  return {r,s,odd,j,D:pow(2n,j),A:pow(3n,odd)};
}
function half(n,max=2048){
  let x=n, a=1n,d=1n,w=[];
  while(w.length<max){
    const b=Number(x&1n);w.push(b);if(b)a*=3n;d*=2n;x=T(x);
    if(2n*a<d)return {w,x};
  }
  return null;
}
const D=16, histogram=Array(D+1).fill(0);
const witnesses=[];
let leaves=0, largest=-1n;
function trie(j,a,w){
  if(j&&2n*a<pow(2n,j)){
    const c=read(w);leaves++;histogram[j]++;if(c.r>largest)largest=c.r;
    for(const t of [0n,1n,2n]){
      let n=c.r+t*c.D,x=n;
      for(const b of w){ok(Number(x&1n)===b);x=T(x);}
      ok(x===c.s+c.A*t);
      if(n>0n){
        ok(6n*x<3n*n+2n*BigInt(c.odd)||c.odd===0&&6n*x<=3n*n);
        if(3n*n>2n*BigInt(c.odd))ok(x<n);
      }
    }
    if(c.r>0n&&3n*c.r<=2n*BigInt(c.odd))witnesses.push(Number(c.r));
    return;
  }
  if(j===D)return;
  trie(j+1,a,[...w,0]);trie(j+1,3n*a,[...w,1]);
}
trie(0,1n,[]);
let surv=0;
for(let n=0;n<2**D;n++) if(!half(BigInt(n),D))surv++;
ok(histogram.reduce((s,c,j)=>s+c*2**(D-j),0)+surv===2**D);
const examples=[3n,7n,15n,27n,41n,97n,703n].map(n=>{
  const a=half(n);ok(a);const c=read(a.w);
  const b=half(a.x);ok(b);const e=read(b.w), q=read([...a.w,...b.w]);
  ok((c.s+c.A*((q.r-c.r)/c.D)-e.r)%e.D===0n);
  ok(q.D===c.D*e.D&&q.A===c.A*e.A);
  return [Number(n),c.j,c.odd,String(a.x)];
});
const rows0=[16,1,3,7,14], rows1=[20,1,2,7,14];
function perms(a){return !a.length?[[]]:a.flatMap((v,i)=>perms(a.filter((_,j)=>j!==i)).map(p=>[v,...p]));}
function edge(rows,i,j){return (rows[i]>>j)&1;}
const V=Array.from({length:5},(_,i)=>i);
ok(!perms(V).some(p=>V.every(i=>V.every(j=>edge(rows0,i,j)===edge(rows1,p[i],p[j])))));
ok(rows0.reduce((s,x,i)=>s+pop((x^rows1[i]).toString(2).split('').map(Number)),0)===2);
function Htable(rows){
  const N=1<<rows.length,A=Array.from({length:N},()=>Array(rows.length).fill(0));
  for(let j=0;j<rows.length;j++)A[1<<j][j]=1;
  for(let s=1;s<N;s++)for(let j=0;j<rows.length;j++)if(s&(1<<j))
    for(let k=0;k<rows.length;k++)if(!(s&(1<<k))&&edge(rows,j,k))
      A[s|(1<<k)][k]+=A[s][j];
  return A.map((r,i)=>i?r.reduce((s,x)=>s+x,0):1);
}
function C(rows,k){
  const H=Htable(rows),N=H.length;let m=Array(N).fill(0);m[0]=1;
  for(let i=0;i<k;i++)m=m.map((_,s)=>{
    let t=0;for(let u=s;;u=(u-1)&s){t+=m[s^u]*H[u];if(!u)break;}return t;
  });
  return m[N-1];
}
for (let k=1;k<=6;k++) for(const w of [rows0,rows1])ok(C(w,k)===k**5+6*k**3+2*k);
function closed(blocks){
  const u=blocks.flat(),n=u.length+2;
  const rows=Array(n).fill(0);rows[0]=((1<<(n-1))-1)^1;rows[n-1]=1;
  for(let i=0;i<u.length;){
    const b=blocks.find((_,k)=>blocks.slice(0,k).reduce((s,x)=>s+x.length,0)===i);
    for(let j=0;j<b.length;j++)rows[1+i+j]=(b[j]<<(1+i))+(((1<<n)-1)^((1<<(1+i+b.length))-1));
    i+=b.length;
  }
  return rows;
}
for(const b of [rows0,rows1])for(let z=0;z<=2;z++){
  const A=[b,...Array.from({length:z},()=>[0])];
  ok(Htable(closed(A)).at(-1)===9+84*2**z);
}
for(const a of [rows0,rows1])for(const b of [rows0,rows1])
  ok(Htable(closed([a,b])).at(-1)===7137);
const R=(s,x)=>s-x;for(const [A,B] of [[7,9],[11,15]]){
  ok(2*A*A-B*B===17);
  for(let x=1;x<=15;x++)ok(R(A*A,R(B*B,R(A*A,x)))===17-x);
}

function leafCounter(j){
  const m=new Map(), Q=Array.from({length:j+1},(_,o)=>pow(3n,o));
  const D=Array.from({length:j+1},(_,o)=>pow(2n,o));
  function count(i,o){
    if(2n*Q[o]<D[i])return i===j?1n:0n;
    if(i===j)return 0n;
    const k=i*(j+1)+o;
    if(!m.has(k))m.set(k,count(i+1,o)+count(i+1,o+1));
    return m.get(k);
  }
  function rank(w){
    let o=0,r=0n;
    for(let i=0;i<j;i++){if(w[i])r+=count(i+1,o);o+=w[i];}
    ok(count(j,o)===1n);
    return r;
  }
  function unrank(r){
    const w=[];let o=0;ok(r>=0n&&r<count(0,0));
    for(let i=0;i<j;i++){
      const n=count(i+1,o); if(r<n) w.push(0);
      else {w.push(1);o++;r-=n;}
    }
    ok(r===0n&&count(j,o)===1n);return w;
  }
  return {count:count(0,0),rank,unrank};
}
for(let j=1;j<=D;j++)ok(leafCounter(j).count===BigInt(histogram[j]));
const W=half(27n).w, book=leafCounter(W.length), rank=book.rank(W);
ok(book.unrank(rank).join('')===W.join(''));
const packet27={count:String(book.count),rank:String(rank),addressBits:(book.count-1n).toString(2).length};
let worst=[0,0],microFailures=[];
for(let n=2;n<=65536;n++){
  const z=half(BigInt(n));
  ok(z&&z.x<BigInt(n));
  if(z.w.length>worst[1])worst=[n,z.w.length];
  if(3*n<=2*pop(z.w))microFailures.push(n);
}
const lift=new Set(Array.from({length:7},(_,i)=>Number((10n+pow(3n,40)*BigInt(i*8))%56n)));
ok(lift.size===7&&[...lift].every(x=>x%8===2));
for(const a of [rows0,rows1])for(const b of [rows0,rows1])
  ok(Htable(closed([a,b,[0],[0],[0]])).at(-1)===56529);

const report={histogram,leaves,surv,largest:String(largest),witnesses,examples,packet27,worst,microFailures,lift:[...lift]};
if(typeof console!=="undefined") console.log(JSON.stringify(report));