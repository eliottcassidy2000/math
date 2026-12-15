const get=(l,r)=>{
 const s=new Uint8Array(Math.floor(Math.sqrt(r))+1),mark=new Uint8Array(r-l+1);
 for(let p=2;p<s.length;p++)if(!s[p]){
  for(let q=p*p;q<s.length;q+=p)s[q]=1;
  for(let q=Math.max(p*p,Math.ceil(l/p)*p);q<=r;q+=p)mark[q-l]=1;
 }
 return [...mark].flatMap((v,i)=>v?[]:[l+i]);};
const folds=a=>{const R=[a];while(R.at(-1).length>1)R.push(R.at(-1).slice(1).map((x,i)=>Math.abs(x-R.at(-1)[i])));return R;};
const pats=[[17049127,17051887],[93685321,93688193],[93685357,93688303]];
const P=pats.map(([l,r])=>get(l,r)), X=P.map(p=>p.slice(1).map((a,i)=>(a-p[i])/2)), J=X.map(a=>a.indexOf(90));
function source(R,t,j){
 let toll=0,turn=[];
 while(t>0){const [l,r]=[R[t-1][j],R[t-1][j+1]],s=+(r>l);
  if(l===r)throw Error("tie on nonzero route");toll+=Math.min(l,r);turn.push(s);j+=s;t--;}
 return {j,toll,steps:turn.join("")};
}
function eventual(a,i){
 let r=a.map((x,j)=>j===i?[1,0]:[0,x]),L=0,loc=null,t=0;
 while(r.length>1){t++;r=r.slice(1).map(([a,b],j)=>{let c=a-r[j][0],e=b-r[j][1];if(c<0||!c&&e<0){c=-c;e=-e;}if(c&&-e>L){L=-e;loc=[t,j];}return [c,e];});}
 return {L,coef:r[0],loc};
}
const V=(j,x)=>folds(X[j].map((v,k)=>k===J[j]?x:v));
const cmp=(x,y)=>x[0]*y[1]-x[1]*y[0],abs=x=>x<0n?-x:x;
function rat(a,b=1n){if(b<0n){a=-a;b=-b;}let u=abs(a),v=b;while(v){let w=u%v;u=v;v=w;}return [a/u,b/u];}
function join(A,B){let i=0,j=0,out=[];
 while(i<A.length&&j<B.length){
  const a=A[i],b=B[j],l=cmp(a[0],b[0])>=0n?a[0]:b[0],r=cmp(a[1],b[1])<=0n?a[1]:b[1],m=a[2]-b[2],c=a[3]-b[3];
  function add(x,y,s){let D=out.at(-1);if(D&&cmp(D[1],x)===0n&&D[2]===s*m&&D[3]===s*c)D[1]=y;else out.push([x,y,s*m,s*c]);}
  if(cmp(l,r)<0n){const root=m?rat(-c,m):null;if(root&&cmp(l,root)<0n&&cmp(root,r)<0n){let s=m>0n?1n:-1n;add(l,root,-s);add(root,r,s);}
  else {const v=m*(l[0]*r[1]+r[0]*l[1])+2n*c*l[1]*r[1];add(l,r,v<0n?-1n:1n);}}
  const order=cmp(a[1],b[1]);if(order<=0n)i++;if(order>=0n)j++;
 }
 return out;
}
function ap(a,j,lo=80n,hi=150n){let R=a.map((x,k)=>[[[lo,1n],[hi,1n],k===j?1n:0n,k===j?0n:BigInt(x)]]);while(R.length>1)R=R.slice(1).map((x,i)=>join(x,R[i]));return R[0];}
function short(P){return P.map(z=>z.map(y=>Array.isArray(y)?y.map(String).join("/"):String(y)));}

const g=(a,b)=>a===b;
const a=X[2],j=J[2],z=a.slice(0,155),T=rat(1100n,13n),W=ap(z,j,82n,121n);
if(W.length!==274||J[2]!==4||P[2].length!==162)throw Error("source and pieces");
function evalP(P,x){const w=P.find(z=>cmp(z[0],x)<=0n&&cmp(x,z[1])<=0n);return rat(w[2]*x[0]+w[3]*x[1],x[1]);}
for(const [i,L,m,c] of [[0,121,0,20],[1,79,0,0],[2,80,1,-80],[3,79,0,1],[4,80,1,-80]]){
 const t=eventual(a.slice(i,i+155),j-i);if(t.L!==L||String(t.coef)!==String([m,c]))throw Error([i,t]);
}
for(const [l,r,m,b] of W){
 const low=cmp(l,T)>=0n?l:T;
 if(cmp(low,r)>0n)continue;
 for(const q of [low,r])if((m-1n)*q[0]+(b+82n)*q[1]>0n)throw Error("above the chamber");
}
const h=W.find(v=>cmp(v[0],T)<0n&&cmp(T,v[1])<0n);
if(h[2]!==-12n||h[3]!==1018n||cmp(evalP(W,T),rat(34n,13n)))throw Error("last sharp crossing");
const near=ap(z,j,89n,91n).filter(v=>cmp(v[0],[90n,1n])<=0n&&cmp([90n,1n],v[1])<=0n);
if(JSON.stringify(short(near))!==JSON.stringify([["2159/24","90/1","24","-2156"],["90/1","1531/17","-12","1084"]]))throw Error("slope");
for(let x=82;x<=183;x++) {
 const q=folds(a.map((v,k)=>k===j?x:v)), v=q[154], w=v[0];
 if(String(v)!==String([w,0,x-80,1,x-80,0,0]))throw Error([x,v]);
 if(x>=85&&q.at(-1)[0]!==w)throw Error("decoupling");
 if(x<=121&&cmp(evalP(W,rat(BigInt(x))),rat(BigInt(w))))throw Error("direct agreement");
}
console.log({pieces:W.length,lastBoundary:"1100/13",leftSlope:"24",rightSlope:"-12",p:[P[2][j],P[2][j+1]]});
