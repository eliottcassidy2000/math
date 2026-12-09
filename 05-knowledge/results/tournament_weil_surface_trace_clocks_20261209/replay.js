
const mod=(a,p)=>(a%p+p)%p;
const ck=(x,msg)=>{if(!x)throw Error(msg)};
function field(p,m){
 const Q=p**m;
 function digs(x,d){return Array.from({length:d},()=>{const y=x%p;x=Math.floor(x/p);return y})}
 function rem(a,b){a=a.slice();for(let i=a.length-1;i>=b.length-1;i--){
   const c=a[i];if(c)for(let j=0;j<b.length;j++)a[i-b.length+1+j]=mod(a[i-b.length+1+j]-c*b[j],p)
 }return a.slice(0,b.length-1)}
 let f;
 for(let i=0;i<Q;i++){let h=[...digs(i,m),1];
   if(m>1&&h[0]===0)continue;
   let ok=true;
   for(let d=1;d<=Math.floor(m/2)&&ok;d++)for(let j=1;j<p**d&&ok;j++){
     if(j%p===0)continue;
     if(rem(h,[...digs(j,d),1]).every(x=>x===0))ok=false;
   }
   if(ok){f=h;break}
 }
 ck(f,"irreducible modulus");
 const all=Array.from({length:Q},(_,i)=>digs(i,m));
 const enc=(a)=>a.reduce((t,v,i)=>t+v*p**i,0);
 function add(a,b){return enc(all[a].map((x,i)=>mod(x+all[b][i],p)))}
 function sub(a,b){return enc(all[a].map((x,i)=>mod(x-all[b][i],p)))}
 function mul(a,b){let c=Array(2*m-1).fill(0);for(let i=0;i<m;i++)for(let j=0;j<m;j++)c[i+j]=mod(c[i+j]+all[a][i]*all[b][j],p);return enc(rem(c,f))}
 function pow(a,n){let s=1;for(;n;n>>=1,a=mul(a,a))if(n&1)s=mul(s,a);return s}
 let T=[],chi=Array(Q).fill(-1);chi[0]=0;
 for(let x=0;x<Q;x++){
   let z=x,t=0;for(let j=0;j<m;j++,z=pow(z,p))t=add(t,z);
   ck(t<p,"trace is in base");T.push(t);if(x)chi[mul(x,x)]=1
 }
 return {p,m,Q,add,sub,mul,T,chi,f,pow}
}
const make=(n,fn)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>fn(i,j)));
const mm=(A,B)=>make(A.length,(i,j)=>A[i].reduce((s,a,k)=>s+a*B[k][j],0));
const eye=n=>make(n,(i,j)=>+(i===j));
function mp(A,n){let z=eye(A.length);while(n--)z=mm(z,A);return z}
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const sig=(p,a)=> a%p===0?0:Array.from({length:p-1},(_,i)=>(i+1)**2%p).includes(mod(a,p))?1:-1;
function curve(E,q,t){
 let z=1;for(let x=0;x<E.Q;x++)z+=1+E.chi[E.add(E.sub(E.pow(x,q),x),t)];return z
}
const summary=[];let field27;
for(let [p,ms] of [[3,[1,2,3,4,5,6]],[7,[1,2,3]],[11,[1,2]]]){
 const K=make(p,(i,j)=>1+sig(p,j-i));
 for(let m of ms){
   const E=field(p,m),sgn=m%2?1:-1;
   if(p===3&&m===3)field27=E;
   for(let t of [0,1]){
     let base=make(p,(i,j)=>K[i][mod(j-t,p)]),want=mp(base,m),diag=0;
     for(let x=0;x<E.Q;x++){
       let row=Array(p).fill(0);
       for(let y=0;y<E.Q;y++)row[E.T[y]]+=1+sgn*E.chi[E.sub(E.sub(y,t),x)];
       ck(eq(row,want[E.T[x]]),"exact row quotient");
     }
     for(let i=0;i<p;i++)diag+=want[i][i];
     let points=curve(E,p,t);
     if(points!==null)ck(points===1+2*E.Q-diag,"elliptic Frobenius");
     if(p===3||m>1)summary.push({p,m,t,diag,points});
   }
 }
}
const E=field27,Q=27, s=9;
const verts=Array.from({length:Q},(_,i)=>i).sort((a,b)=>E.T[a]-E.T[b]||a-b);
const target=make(Q,(i,j)=>+(E.chi[E.sub(verts[j],verts[i])]===1));
const start=make(Q,(i,j)=>{
 let a=Math.floor(i/s),b=Math.floor(j/s),d=mod(j-i,s);
 if(a===b)return +(1<=d&&d<=4);
 if(a>b)return +(1>mod(i-j,s)||mod(i-j,s)>(s-3*sig(3,a-b))/2);
 return +(1<=d&&d<=(s-3*sig(3,b-a))/2)
});
const counts=(A,i)=>[0,1,2].map(a=>A[i].slice(a*s,(a+1)*s).reduce((z,b)=>z+b,0));
function defect(A){
 let t=0;for(let i=0;i<Q;i++)for(let j=0;j<Q;j++)if(i!==j){
  const wins=A[i].reduce((u,a,l)=>u+a*A[j][l],0);
  t+=(4*(wins-(Q-3)/4))**2
 }return t
}
const K4=A=>mp(make(Q,(i,j)=>2*A[i][j]+(i===j)),4).reduce((z,row,i)=>z+row[i],0);
let defect0=defect(start),defect1=defect(target);
ck(defect0>=25920&&defect1===0,"interior distinction");
ck(K4(start)===Q**4+(Q-1)*Q**2+defect0&&K4(target)===Q**4+(Q-1)*Q**2+defect1,"fourth weight");
const A=start.map(r=>r.slice());
for(let i=0;i<Q;i++)ck(eq(counts(A,i),counts(target,i)),"same exact boundary");
let long=0,tri=0,quad=0;
const fiber=i=>(i/s)|0;
const admissible=(i,j,a,b)=>(fiber(i)===a&&fiber(j)===b)||(fiber(j)===a&&fiber(i)===b);
function turn(v){
 ck(v.every((x,i)=>A[x][v[(i+1)%v.length]]),"directed short cycle");
 for(let i=0;i<v.length;i++){let a=v[i],b=v[(i+1)%v.length];A[a][b]=0;A[b][a]=1}
 if(v.length===3)tri++;else quad++;
 for(let i=0;i<Q;i++)ck(eq(counts(A,i),counts(target,i)),"preserve boundary at each move")
}
function short(v,intra){
 if(v.length===(intra?3:4)){turn(v);return}
 let k=intra?2:3;
 let p=v.slice(0,k+1),q=[...v.slice(k),v[0]];
 if(A[v[k]][v[0]]){short(p,intra);short(q,intra)}else{short(q,intra);short(p,intra)}
}
let wrong0=0;
for(let i=0;i<Q;i++)for(let j=0;j<i;j++)if(A[i][j]!==target[i][j])wrong0++;
for(let a=0;a<3;a++)for(let b=a;b<3;b++)while(true){
 const bad=(i,j)=>admissible(i,j,a,b)&&A[i][j]&&!target[i][j];
 let i=A.findIndex((row,u)=>row.some((v,j)=>bad(u,j)));
 if(i<0)break;
 let seen=[];
 while(!seen.includes(i)){
  seen.push(i);let j=A[i].findIndex((v,j)=>bad(i,j));ck(j>=0,"balanced disagreement");i=j;
 }
 short(seen.slice(seen.indexOf(i)),a===b);long++;ck(long<=wrong0,"strict progress");
}
ck(eq(A,target),"construct physical correction");

const H=field(3,6),q=27,m=2;
let V=Array.from({length:H.Q},(_,i)=>i).filter(x=>H.pow(x,q)===x);
const iof=new Map(V.map((x,i)=>[x,i]));
const tr=Array.from({length:H.Q},(_,x)=>iof.get(H.add(x,H.pow(x,q))));
const sq=new Set(V.filter(Boolean).map(x=>H.mul(x,x)));
const chi0=x=>x===0?0:sq.has(x)?1:-1;
const shift=V.find(x=>x>=3);
const Fc=make(q,(i,j)=>1+chi0(H.sub(H.sub(V[j],shift),V[i]))),Fc2=mp(Fc,2);
for(let x=0;x<H.Q;x++){
 let row=Array(q).fill(0);for(let y=0;y<H.Q;y++)row[tr[y]]+=1-H.chi[H.sub(H.sub(y,shift),x)];
 ck(eq(row,Fc2[tr[x]]),"relative 27 -> 729 all rows");
}
const reps=Array.from({length:q},(_,i)=>tr.indexOf(i));
const sr=new Map();for(let x=0;x<H.Q;x++){const w=H.sub(H.pow(x,q),x);if(!sr.has(w))sr.set(w,x)}
const used=new Set();
for(let X=0;X<H.Q;X++){
 const z=H.sub(H.pow(X,q),X),u=H.add(z,shift),a=iof.get(H.sub(X,sr.get(z)));
 const w=H.sub(H.add(reps[a],shift),u);
 ck(tr[w]===a,"point to boundary site");
 for(let Y=0,j=0;Y<H.Q;Y++)if(H.mul(Y,Y)===u){
   const key=[a,w,j++].join(",");
   ck(!used.has(key),"injective channel");
   const b=H.sub(H.add(reps[a],shift),w);
   ck(b===u&&X===H.add(sr.get(H.sub(u,shift)),V[a]),"point inverse");
   used.add(key)
 }
}
let cov=0;
for(let a=0;a<q;a++)for(let w=0;w<H.Q;w++)if(tr[w]===a){
 const u=H.sub(H.add(reps[a],shift),w),c=1+H.chi[u];cov+=c;
 for(let j=0;j<c;j++)ck(used.has([a,w,j].join(",")),"surjectivity");
}
ck(cov===used.size&&cov+1===1+2*H.Q-Fc2.reduce((z,row,i)=>z+row[i],0),"curve channels match diagonal");
const ans={summary,relative27to729:{shift,points:cov+1},defect0,defect1,wrong0,long,tri,quad};console.log(JSON.stringify(ans,null,2));
