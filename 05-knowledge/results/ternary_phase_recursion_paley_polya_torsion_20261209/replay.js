
const ck=(x,m)=>{if(!x)throw Error(m)};
function green(e,N) {
 let Z=0;
 for(let i=0;i<N;i++){
   const u=2*Math.PI*(i+.5-N/2)/N;
   for(let j=0;j<N;j++){
     const v=2*Math.PI*(j+.5-N/2)/N;
     const Q=(2/9)*((1-Math.cos(u))+(1-Math.cos(v))+(1-Math.cos(u-v)));
     const R=Math.sqrt(Math.max(0,1-Q));
     const A=(1-2*e)*Q+2*e,B=2*e*R;
     const d=Math.sqrt((A-B)*(A+B));
     Z+=(1+(1-2*e)*R*B/(A+d))/d;
   }
 }
 return Z/(N*N)
}
const greens=[1/8,1/32,1/128,1/512,1/2048].map(e=>[e,green(e,1200)]);
const c=3*Math.sqrt(3)/(4*Math.PI);
const mod=n=>(n%7+7)%7;
const Q=343,ds=Array.from({length:Q},(_,x)=>[x%7,Math.floor(x/7)%7,Math.floor(x/49)]);
const enc=(d)=>mod(d[0])+7*mod(d[1])+49*mod(d[2]);
const add=(x,y)=>enc(ds[x].map((xv,k)=>xv+ds[y][k]));
const sub=(x,y)=>enc(ds[x].map((xv,k)=>xv-ds[y][k]));
function mul(x,y){
 let c=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]+=ds[x][i]*ds[y][j];
 for(let k=4;k>=3;k--)c[k-3]+=2*c[k];
 return enc(c);
}
function pow(x,n){let v=1;while(n){if(n&1)v=mul(v,x);x=mul(x,x);n>>=1}return v}
const div=(a,b)=>{ck(b!==0,"division");return mul(a,pow(b,341))};
function plus(P,R){
 if(!P)return R;if(!R)return P;
 if(P[0]===R[0]&&add(P[1],R[1])===0)return null;
 let d,s;
 if(P[0]===R[0]){ck(P[1]===R[1],"same x");d=mul(2,P[1]);s=mul(3,mul(P[0],P[0]));}
 else{d=sub(R[0],P[0]);s=sub(R[1],P[1]);}
 let u=div(s,d),x=sub(sub(mul(u,u),P[0]),R[0]),y=sub(mul(u,sub(P[0],x)),P[1]);
 return [x,y]
}
function times(P,n){let s=null;while(n){if(n&1)s=plus(s,P);P=plus(P,P);n>>=1}return s}
const pts=[null],ys=Array.from({length:Q},()=>[]);
for(let y=0;y<Q;y++)ys[mul(y,y)].push(y);
for(let x=0;x<Q;x++)for(let y of ys[add(pow(x,3),1)])pts.push([x,y]);
ck(pts.length===324&&pts.every(p=>!times(p,18)),"full 18-torsion");
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b),ker=pts.filter(p=>!times(p,3));
let fixed=0;
for(let P of ker)if(!P||eq(P,P.map(x=>pow(x,7))))fixed++;
ck(ker.length===9&&fixed===3,"unipotent nine-ports");
const controls=[7,13,19,31,37,43].map(p=>{
 const S=new Set(Array.from({length:p},(_,i)=>i*i%p));
 let N=1;
 for(let x=0;x<p;x++){let t=(x**3+1)%p;N+=t===0?1:S.has(t)?2:0;}
 return [p,N,Array.from({length:p},(_,i)=>i**3%p).includes(p-4)]
});
console.log(JSON.stringify({greens,asymptoticCoefficient:c,apparentSlopes:greens.slice(1).map((z,i)=>(z[1]-greens[i][1])/Math.log(4)),points343:pts.length,torsion3:ker.length,fixed,controls}));
