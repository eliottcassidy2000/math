function test(N,D){
const a=new Uint8Array(N),p=[];for(let i=2;i<N;i++)if(!a[i]){if(i>=3)p.push(i); if(i*i<N)for(let j=i*i;j<N;j+=i)a[j]=1;}const z=p.slice(1).map((x,i)=>(x-p[i])/2);
const g=(a,b)=>b?g(b,a%b):Math.abs(a);
function S(t,i){let l=99999,u=0,h=0,b=0;for(let j=0;j<=t;j++){const x=z[i+j];l=Math.min(l,x);u=Math.max(u,x);h=g(h,x-z[i]);if((j&t)===j)b^=x;}if(!h)return new Set([0]);const r=new Set();for(let y=(b&(h&-h))?h:0;y<=u-l;y+=2*h)r.add(y);return r;}
let ref=null,pair=null,kept=null,actual=z,C=[0,0,0,0,0,0,0,0],ex=[];
const hist=[]; const hists=[]; const rib=[]; const H=1+Math.max(...z),U=x=>Math.floor(x/H),V=x=>x%H;
function step(B,F,clean){const P=[];for(let i=0;i<F.length-1;i++){
const Y=new Map(),R=new Set();for(const q of B[i+1]){const y=U(q);if(!Y.has(y))Y.set(y,[]);Y.get(y).push(V(q));}for(const q of B[i]){const x=U(q),y=V(q),d=Math.abs(x-y);if(!F[i].has(d))continue;for(const z of (Y.get(y)??[])){const e=Math.abs(y-z);if(F[i+1].has(e))R.add(d*H+e);}}P.push([...R]);}if(clean){
for(let i=1;i<P.length;i++){const r=new Set(P[i-1].map(V));P[i]=P[i].filter(q=>r.has(U(q)));}
for(let i=P.length-2;i>=0;i--){const r=new Set(P[i+1].map(U));P[i]=P[i].filter(q=>r.has(V(q)));}}
return P;}
function marg(B){const r=[new Set(B[0].map(U))];for(let i=0;i<B.length;i++){let s=new Set(B[i].map(V));if(i+1<B.length){let p=new Set(B[i+1].map(U));s=new Set([...s].filter(v=>p.has(v)));}r.push(s);}return r;}
for(let t=1;t<=D;t++){actual=actual.slice(1).map((v,i)=>Math.abs(v-actual[i]));if(t<2)continue;const F=actual.map((_,i)=>S(t,i));if(t===2){ref=F;pair=F.slice(0,-1).map((x,i)=>[...x].flatMap(a=>[...F[i+1]].map(b=>a*H+b)));kept=pair;hist[t]=F;hists[t]=F;rib[t]=kept;continue;}
ref=F.map((R,i)=>{let T=new Set();for(const a of ref[i])for(const b of ref[i+1]){const c=Math.abs(a-b);if(R.has(c))T.add(c);}return T;});
pair=step(pair,F,false);kept=step(kept,F,true);const M=marg(pair),K=marg(kept);
hist[t]=K;hists[t]=F;rib[t]=kept;
for(let i=0;i<ref.length;i++){if(!K[i].has(actual[i])||[...K[i]].some(x=>!M[i].has(x))||[...M[i]].some(x=>!ref[i].has(x)))throw [t,i];
for(const [j,x,y] of [[0,ref[i],M[i]],[4,M[i],K[i]]]){
const u=Math.max(...x),v=Math.max(...y);C[j]+=(x.size>y.size);C[j+1]+=u>v;C[j+2]+=(u>1&&v<=1);C[j+3]+=(Math.min(...x)<Math.min(...y));
if((u>v&&!ex[j])||(u>1&&v<=1&&!ex[j+2])){const w=[t,i,p.slice(i,i+t+2),[...x],[...y],actual[i]];if(u>v&&!ex[j])ex[j]=w;if(u>1&&v<=1&&!ex[j+2])ex[j+2]=w;}
}}
}return {C,ex,hist,hists,p,z,rib,H};}

function affine(seeds,ss,i,t,d,rib,H){
 let par=seeds.map(s=>[...s][0]%2), val=seeds.map((s,j)=>s.size===1?BigInt(([...s][0]>>1)&1):1n<<BigInt(j+1));
 let basis=new Map();
 function reduce(x){while(x>>1n){let k=x.toString(2).length; if(!basis.has(k))return x; x^=basis.get(k);}return x;}
 function eq(x){const y=reduce(x);if(y===1n)throw Error("inconsistent");if(y)basis.set(y.toString(2).length,y);}
 if(rib)for(let j=0;j<seeds.length-1;j++){
   let q=rib[t][i+j].map(z=>[Math.floor(z/H),z%H]).filter(([x,y])=>seeds[j].has(x)&&seeds[j+1].has(y));
   for(const [a,b] of [[1,0],[0,1],[1,1]]){
      let vals=new Set(q.map(([x,y])=>(a*(x>>1))^(b*(y>>1))));
      if(vals.size===1)eq((a?val[j]:0n)^(b?val[j+1]:0n)^BigInt([...vals][0]));
   }
 }
 for(let row=t+1;row<=d;row++){
   let v=[],b=[];
   for(let j=0;j<par.length-1;j++){let q=par[j]^par[j+1];let y=(par[j]||par[j+1])?0n:val[j]^val[j+1];b.push(q);v.push(y);
      let S=ss[row][i+j];let zero=S.has(q),one=q===0&&S.has(2);
      if(!zero&&!one)throw Error("screen");if(!zero||!one)eq(y^BigInt(one));
   }
   par=b;val=v;
 }
 let a=reduce(val[0]);return a>>1n?[0,2]:[par[0]+2*Number(a)];
}
const {hist,hists,p,z,rib,H}=test(100000,42);let trials=0, gains=0,one=0,extra=0,ex=[];
for(let t=2;t<=12;t++){
 let last=0;for(let i=0;i<hist[t].length;i++){
   if(Math.max(...hist[t][i])>2){last=i+1;continue;}
   for(let len=2;len<=16&&i-len+1>=last;len++){
      let j=i-len+1,d=t+len-1;let A=affine(hist[t].slice(j,i+1),hists,j,t,d), Ap=affine(hist[t].slice(j,i+1),hists,j,t,d,rib,H),B=hist[d][j]; if(Math.max(...Ap)<Math.max(...A)){extra++;if(ex.length<10)ex.push(['pair',t,d,j,p.slice(j,j+d+2),A,Ap,[...B]]);}
      trials++;if(Math.max(...A)<Math.max(...B)){gains++;if(Math.max(...A)<=1&&Math.max(...B)>1)one++;if(ex.length<4)ex.push([t,d,j,p.slice(j,j+d+2),A,[...B]]);}
   }
 }
}
console.log({trials,gains,one,extra,ex});