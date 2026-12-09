"use strict";
const ck=(a,s)=>{if(!a)throw Error(s);};
const eq=(a,b,s)=>ck(JSON.stringify(a)===JSON.stringify(b),s+" "+JSON.stringify([a,b]));
const R=n=>Array.from({length:n},(_,i)=>i), F=[0,1,2], P=F.flatMap(a=>F.flatMap(b=>F.map(c=>[a,b,c])));
const v=[[0,0,0,0,1],[1,0,0,0,1],[1,0,0,1,2]],u=[[1,0,1],[3,4,5],[5,12,13]];
const pts=P.map(p=>p.reduce((out,q,i)=>{
 const [a,b,c,d,h]=v[q],[r,s,t]=u[i],k=130/(h*t);
 return out.map((x,j)=>x+k*[r*a-s*c,r*b-s*d,s*a+r*c,s*b+r*d][j]);
},[0,0,0,0]).map(BigInt));
const rs=([a,b],[c,d])=>[a+c,b+d],rn=([a,b])=>[-a,-b],rd=(a,b)=>rs(a,rn(b)),rm=([a,b],[c,d])=>[a*c+3n*b*d,a*d+b*c];
const rsc=(a,t)=>a.map(x=>x*t), rzero=([a,b])=>a===0n&&b===0n;
const dxy=(a,b)=>[[a[0]-b[0],a[1]-b[1]],[a[2]-b[2],a[3]-b[3]]];
const norm=([a,b])=>rs(rm(a,a),rm(b,b));
let hits=0,col=0;
for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)for(let k=j+1;k<27;k++){
 const U=dxy(pts[j],pts[i]), V=dxy(pts[k],pts[i]), D=dxy(pts[k],pts[j]);
 const c=rd(rm(U[0],V[1]),rm(U[1],V[0]));
 if(rzero(c)){col++;continue;}
 if(rzero(rd(rm(rm(norm(U),norm(V)),norm(D)),rsc(rm(c,c),67600n))))hits++;
}
eq([col,hits],[27,540],"all circumradius hits");
const S=10n**28n,C=a=>[a*S,a*S];
const fl=(a,b)=>{if(b<0n){a=-a;b=-b;}const q=a/b;return a<0n&&a%b?q-1n:q;};
const ce=(a,b)=>-fl(-a,b);
function sqrt(a){if(a<0n)throw Error("sqrt negative"); if(a<2n)return a;let x=1n<<BigInt(Math.ceil(a.toString(2).length/2));for(;;){const y=(x+a/x)>>1n;if(y>=x)return x;x=y;}}
const sqi=([l,h])=>[sqrt(l*S),sqrt(h*S)+1n];
const plus=([a,b],[c,d])=>[a+c,b+d], neg=([a,b])=>[-b,-a],sub=(a,b)=>plus(a,neg(b));
const ex=a=>a.reduce((x,y)=>[x[0]<y[0]?x[0]:y[0],x[1]>y[1]?x[1]:y[1]]);
const times=(a,b)=>ex(a.flatMap(x=>b.map(y=>[fl(x*y,S),ce(x*y,S)])));
const sq=x=>{const z=times(x,x);return [z[0]<0n?0n:z[0],z[1]];};
const div=(a,b)=>{ck(b[0]>0n,"positive denominator");return ex(a.flatMap(x=>b.map(y=>[fl(x*S,y),ce(x*S,y)])));};
const root3=sqi(C(3n));
const emb=([a,b])=>plus(C(a),times(C(b),root3));
const Q=pts.map(([a,b,c,d])=>[emb([a,b]),emb([c,d])]);
const isIn=(x,a)=>a[0]<=x&&x<=a[1], overlap=(x,y)=>x[0]<=y[1]&&y[0]<=x[1];
const dst=(x,y)=>plus(sq(sub(x[0],y[0])),sq(sub(x[1],y[1])));
const U=16900n*S,ext=[];let chart=0;
for(let i=0;i<27;i++)for(let j=i+1;j<27;j++){
 const a=Q[i], b=Q[j], ds=dst(a,b);
 if(ds[0]>4n*U)continue;
 ck(ds[1]<4n*U,"strict center existence");
 const h=sqi(sub(div(C(16900n),ds),[S/4n,S/4n]));
 const mid=[0,1].map(k=>times(plus(a[k],b[k]),[S/2n,S/2n]));
 const e=[times(h,sub(a[1],b[1])),times(h,sub(b[0],a[0]))];
 for(let s=0;s<2;s++){
   let center=mid.map((x,k)=>s===0?plus(x,e[k]):sub(x,e[k]));
   if(Q.some(P=>P.every((X,k)=>overlap(X,center[k]))))chart++;else ext.push({i,j,center});
 }
}
eq([chart,ext.length],[405,237],"all exterior two-contact centers");
const co=F.flatMap(a=>F.map(b=>[a,b])).filter(([a,b])=>a&&b).map(([a,b])=>P.map(([x,y,z])=>(x+a*y+b*z)%3));
let risky=0,min=U*100n;
for(let i=0;i<ext.length;i++)for(let j=i+1;j<ext.length;j++){
 const a=ext[i],b=ext[j];
 if(!co.some(c=>c[a.i]!==c[a.j]&&c[b.i]!==c[b.j]&&(c[a.i]+c[a.j]-c[b.i]-c[b.j])%3===0))continue;
 risky++;
 const d=dst(a.center,b.center);
 ck(!isIn(U,d),"unsafe interval; two forced exterior points might be adjacent");
 const m=d[0]>U?d[0]-U:U-d[1]; if(m<min)min=m;
}
eq(risky,18489,"dangerous pair count");
ck(min*10000n>3667n*S,"strict interval gap greater than 0.3667");
const An=29185n,Ad=4225n,delta=4n*An*Ad-(An-2n*Ad)**2n;
eq(String(delta),String(3n*65n*65n*4993n),"auxiliary triangle discriminant");
ck(An>6n*Ad&&An<7n*Ad&&4993n%3n!==0n&&70n*70n<4993n&&4993n<71n*71n,"positive discriminant and new quadratic");
console.log("PASS: exact circumradii, outward-certified two-vertex exclusion, and distinct external triangle.");

const Vcorner=[[C(0n),C(0n)],[C(1n),C(0n)],[[S/2n,S/2n],times(root3,[S/2n,S/2n])]];
const zadd=(a,b)=>[plus(a[0],b[0]),plus(a[1],b[1])],zsub=(a,b)=>[sub(a[0],b[0]),sub(a[1],b[1])];
const zm=(a,b)=>[sub(times(a[0],b[0]),times(a[1],b[1])),plus(times(a[0],b[1]),times(a[1],b[0]))];
const zscale=(a,k)=>[times(a[0],k),times(a[1],k)];
const avg=zscale(Vcorner.reduce(zadd),div(C(1n),C(3n)));
const pegs=[];
for(const [a,b,c] of [[8n,4n,5n],[18n,12n,13n],[129n,112n,65n]]){
 const l=div(C(a*a+b*b),C(c*c)), x=div(sub(l,C(2n)),C(2n));
 const raw=[div(C(a),C(c)),div(C(b),C(c))];
 const center=zscale(zm(raw,avg),C(130n));
 const rot=zscale(zm(raw,[x,sqi(sub(l,sq(x)))]),div(C(1n),l));
 for(const v of Vcorner)pegs.push(zadd(center,zscale(zm(rot,zsub(v,avg)),C(130n))));
}
const all=Q.concat(pegs), nb=all.map(()=>[]);
for(let i=0;i<all.length;i++)for(let j=i+1;j<all.length;j++)if(isIn(U,dst(all[i],all[j]))){nb[i].push(j);nb[j].push(i);}
eq(pegs.map((_,i)=>nb[i+27].filter(t=>t<27)),[[0],[12],[24],[0],[10],[20],[0],[13],[26]],"only the intended old anchors");
const ct=P.map(x=>x.reduce((a,b)=>a+b,0)%3);
function color(i){
 if(i===36)return true;
 for(let c=0;c<4;c++)if(nb[i].every(j=>ct[j]!==c)){ct[i]=c;if(color(i+1))return true;}
 ct.length=i;return false;
}
ck(color(27),"four colors suffice for the certified supergraph");
console.log("PASS: explicit 36-site four-chromatic extension; auxiliary colors "+ct.slice(27));
