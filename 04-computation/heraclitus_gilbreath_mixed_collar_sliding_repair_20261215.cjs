function primeRow(){
 const p=191913031,L=p-30000,H=p+30000,c=new Uint8Array(H-L+1);
 for(let q=2;q*q<=H;q++){let prime=true;for(let d=2;d*d<=q;d++)if(q%d===0){prime=false;break}if(!prime)continue;for(let j=Math.ceil(L/q)*q;j<=H;j+=q)c[j-L]=1}
 const P=[];for(let x=L;x<=H;x++)if(!c[x-L])P.push(x);
 const k=P.indexOf(p);if(k<200)throw Error('anchor');
 const depth=172,lo=38,hi=68;
 let row=P.slice(k+lo-depth,k+hi+1);
 for(let t=0;t<depth;t++)row=row.slice(1).map((v,i)=>Math.abs(v-row[i]));
 return {row,lo};
}
function apex(x){while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x[0]}
function fixture(start,n=19){
 const {row,lo}=primeRow();
 const b=row.slice(start-lo,start-lo+n),I=b.flatMap((v,j)=>v===0||v===4?[j]:[]);
 const A=[];for(let m=0;m<1<<I.length;m++){
 const x=b.slice();I.forEach((j,l)=>{if(m>>l&1)x[j]=4-x[j]});
 const a=apex(x.slice(0,-1)),d=apex(x.slice(1)); A.push([a,d,Math.abs(a-d)]);
 }return {start,b,I,A};
}
function par(n){let p=0;for(;n;n&=n-1)p^=1;return p}
function profile(start,n=19){
 const {b,I,A}=fixture(start,n);
 const deps=[0,1,2].map(k=>I.filter((_,i)=>A.some((v,j)=>v[k]!==A[j^(1<<i)][k])).map(j=>start+j));
 const flags=A.map(v=>v.map(y=>+(y>4)));
 const ok=Q=>{const seen=new Map();for(let m=0;m<A.length;m++){let [L,R,C]=flags[m];const key=[L,R,...Q.map(q=>q(m))].join();if(seen.has(key)&&seen.get(key)!==C)return false;seen.set(key,C)}return true};
 const bits=I.map((j,i)=>m=>m>>i&1);
 const count=(m,j,k,normalized)=>I.reduce((acc,e,i)=>acc+(j<=e&&e<=k? normalized?(m>>i&1):((m>>i&1)^ +(b[e]===4)):0),0);
 const intervals=[];for(let j=0;j<b.length;j++)for(let k=j;k<b.length;k++)intervals.push([j,k]);
 const ints=normalized=>intervals.filter(([j,k])=>ok([m=>count(m,j,k,normalized)])).map(v=>v.map(z=>start+z));
 const xor=[];if(!ok([]))for(let q=1;q<A.length;q++)if(ok([m=>par(q&m)]))xor.push(I.filter((_,j)=>q>>j&1).map(j=>j+start));
 const two=[];for(let i=0;i<bits.length;i++)for(let j=i+1;j<bits.length;j++)if(ok([bits[i],bits[j]]))two.push([I[i]+start,I[j]+start]);
 const S=[0,1,2].map(k=>[...new Set(A.map(v=>v[k]))].sort((a,b)=>a-b));
 return {start,n,b,count:A.length,act:A[0],S,deps,xor,two,raw:ints(false),norm:ints(true),no:ok([])};
}

const ck=(x,msg)=>{if(!x)throw Error(msg)};
const equal=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const left=[10,6,2,2,6,2,6,2];
const out=[];
for(const st of [42,43,44]){
 const z=fixture(st),p=profile(st);
 const bit=(m,j)=>m>>z.I.indexOf(j-st)&1;
 for(let m=0;m<z.A.length;m++){
  const h=left[bit(m,44)+2*bit(m,48)+4*bit(m,50)];
  const pred=st===42?[2,h,Math.abs(2-h)]:st===43?[h,2,Math.abs(2-h)]:[2,0,2];
  ck(equal(z.A[m],pred),"height table");
 }
 if(st!==44){
  ck(!p.no&&equal(p.xor,[[44,50]])&&equal(p.two,[[44,50]])&&!p.raw.length&&!p.norm.length,"repair banks");
  for(let j=0;j<19;j++)for(let k=j;k<19;k++){
   const cover=x=>j+st<=x&&x<=k+st;
   const witness=!cover(44)?[44]:!cover(50)?[50]:[46,50];
   let m=0;for(const x of witness)m|=1<<z.I.indexOf(x-st);
   const raw=u=>z.I.reduce((acc,i,l)=>acc+(j<=i&&i<=k?+(z.b[i]===4)^(u>>l&1):0),0);
   ck(raw(0)===raw(m)&&z.A[m][2]===4,"actual raw collision");
  }
 }else ck(p.no,"right slide constant");
 out.push({start:st,completions:p.count,actual:p.act,repair:p.no?[]:p.xor});
}
console.log(JSON.stringify(out));
