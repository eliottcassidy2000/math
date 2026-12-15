function check(n){
const N=1<<n, ambient=(1<<N)-1;
const members=mask=>{const out=[];for(let v=0;v<N;v++)if(mask>>v&1)out.push(v);return out;};
function sum(a,b){let c=0;for(const x of members(a))for(const y of members(b))c|=1<<(x^y);return c;}
const spaces=[1],known=new Set(spaces);for(let i=0;i<spaces.length;i++)for(let v=0;v<N;v++){
 const s=sum(spaces[i],1|(1<<v));if(!known.has(s)){known.add(s);spaces.push(s);}}
const pairs=Array.from({length:ambient+1},()=>null),dim=new Int8Array(ambient+1);
for(const x of spaces){dim[x]=Math.log2(members(x).length);const m=new Uint16Array(ambient+1);for(const y of spaces)m[y]=sum(x,y);pairs[x]=m;}
const add=(x,y)=>pairs[x][y];
function dist4(F,G){
 let w=0;for(let i=0;i<F.length-1;i++)for(let j=0;j<G.length-1;j++){
  const c=dim[F[i]&G[j]]-dim[F[i+1]&G[j]]-dim[F[i]&G[j+1]]+dim[F[i+1]&G[j+1]];
  if(c<0)throw Error("joint measure");w+=c*(i-j)**2;
 }
 return w;
}
let counted=0, histogram={};
for(const a of spaces)for(const b of spaces)for(const c of spaces){
 const i=a&b&c,s=add(add(a,b),c),d=add(add(a&b,a&c),b&c);
 const R=[add(b&c,a&add(b,c)),add(a&c,b&add(a,c)),add(a&b,c&add(a,b))];
 const e=dim[a]+dim[b]+dim[c]-dim[s]-dim[a&b]-dim[a&c]-dim[b&c]+dim[i];
 const w=add(R[0],R[1]);
 if(e<0||dim[w]!==dim[d]+2*e)throw Error("delta");
 for(let k=0;k<3;k++){
  if(dim[R[k]]!==dim[d]+e|| (R[k]&R[(k+1)%3])!==d||add(R[k],R[(k+1)%3])!==w)throw Error("defect lines");
 }
 const flags=R.map(r=>[ambient,s,s,r,r,i,i,1]);
 const center=[ambient,s,s,w,d,i,i,1], direct=[ambient,s,s,d,d,i,i,1];
 for(let k=0;k<3;k++){
  if(dist4(flags[k],flags[(k+1)%3])!==8*e||dist4(flags[k],center)!==2*e||dist4(flags[k],direct)!==4*e)throw Error("metric");
 }
 histogram[e]=(histogram[e]??0)+1;counted++;
}
return {n,spaces:spaces.length,counted,histogram};
}
function places(limit=250){
 const a4=-15745932530829089880n,a6=24028219957095969426339278400n;
 const marks=[[2188064030n,-7124272297330n],[-2815745040n,-214568724545880n],[3643261410n,-122557804465830n],[-4581539664n,2290769832n],[-1236230160n,203972501847720n]];
 const pts=[];for(let p=3;p<limit;p+=2){if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 const mod=a=>(a%p+p)%p, red=a=>mod(Number(a%BigInt(p))),u=red(16n*a4),v=red(64n*a6);
 const f=x=>mod(((x+1)*x+u)*x+v),df=x=>mod((3*x+2)*x+u);
 const inv=a=>{let n=p-2,b=mod(a),r=1;while(n){if(n&1)r=mod(r*b);n>>=1;b=mod(b*b);}return r;};
 const vals=Array.from({length:p},(_,x)=>x);if(vals.some(x=>!f(x)&&!df(x)))continue;
 const point=(x,y)=>[red(4n*x),red(4n*(2n*y+x))],K=q=>q?q.join(","):"O";
 function add(A,B){
  if(!A)return B;if(!B)return A;
  const [x,y]=A,[z,w]=B;if(x===z&&!mod(y+w))return null;
  const k=x===z?mod(df(x)*inv(2*y)):mod((y-w)*inv(x-z));
  const X=mod(k*k-1-x-z);return [X,mod(k*(x-X)-y)];
 }
 const roots=Array.from({length:p},()=>[]);for(const y of vals)roots[mod(y*y)].push(y);
 const E=[null,...vals.flatMap(x=>roots[f(x)].map(y=>[x,y]))];
 const D=new Set(E.map(P=>K(add(P,P)))),P=marks.map(a=>point(...a));
 let mask=0;for(let s=0;s<32;s++){
  let q=null;for(let j=0;j<5;j++)if(s>>j&1)q=add(q,P[j]);
  if(D.has(K(q)))mask|=1<<s;
 }
 pts.push({p,count:E.length,mask});
 }
 const all=m=>Array.from({length:32},(_,s)=>s).filter(s=>m>>s&1);
 const d=m=>Math.log2(all(m).length),sum=(a,b)=>{let z=0;for(const x of all(a))for(const y of all(b))z|=1<<(x^y);return z;};
 const desc=(a,b,c)=>{const aa=a.mask,bb=b.mask,cc=c.mask,s=sum(sum(aa,bb),cc),i=aa&bb&cc,D=sum(sum(aa&bb,aa&cc),bb&cc);
  const e=d(aa)+d(bb)+d(cc)-d(s)-d(aa&bb)-d(aa&cc)-d(bb&cc)+d(i);
  return {p:[a.p,b.p,c.p],count:[a.count,b.count,c.count],dim:[d(aa),d(bb),d(cc)],delta:e,a:all(aa),b:all(bb),c:all(cc),D:all(D),paired:[all(sum(aa&bb,cc&sum(aa,bb))),all(sum(aa&cc,bb&sum(aa,cc))),all(sum(bb&cc,aa&sum(bb,cc)))]};
 };
 let first=null,max=null,hist={};
 for(let i=0;i<pts.length;i++)for(let j=i+1;j<pts.length;j++)for(let k=j+1;k<pts.length;k++){
   const x=desc(pts[i],pts[j],pts[k]);hist[x.delta]=(hist[x.delta]??0)+1;
   if(x.delta){first??=x;if(!max||x.delta>max.delta)max=x;}
 }
 const old=desc(...[53,59,73].map(p=>pts.find(t=>t.p===p)));return {places:pts.length,first,max,old,hist};
}
console.log(JSON.stringify({spaces:[1,2,3,4].map(check),places:places()},null,2));
