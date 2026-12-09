(function replay(log) {
const ck=(x,s)=>{if(!x)throw Error(s)},S=[0,1,2,3],gcd=(a,b)=>b?gcd(b,a%b):a;
const F=[0,1].map(e=>S.map(s=>((e^((s>>1)|(s&1)))<<1)|(s>>1)));
const step=(f,e)=>f.map(s=>F[e][s]),word=w=>[...w].reduce(step,S);
const image=f=>[...new Set(f)].sort().join("");
const parts=f=>[...new Set(f)].map(y=>S.filter(s=>f[s]===y).join("")).sort().join("|");
function profile(f){
 const W=[],active=new Set();
 for(let s of S){if(active.has(s))continue;let a=f[s],n=1;
 for(;a!==s&&n<4;++n)a=f[a];
 if(a===s){W.push(n);for(;!active.has(a);a=f[a])active.add(a);}}
 const gap=Math.max(...S.map(s=>{let d=0;for(;!active.has(s);s=f[s])++d;return d;}));
 return [W.sort().join(),gap];
}
const Q=[S],seen=new Set([S.join()]);
for(let i=0;i<Q.length;i++)for(let e of [0,1]){const f=step(Q[i],e),k=f.join();if(!seen.has(k)){seen.add(k);Q.push(f);}}
ck(Q.length===41,"semigroup");
const I=new Set(Q.map(image));
for(let m=1;m<16;++m){let s=S.filter(a=>m&(1<<a)).join("");ck(I.has(s)===!["13","013","123"].includes(s),"image "+s);}
ck(new Set(Q.map(parts)).size===6,"partitions");
ck([...new Set(Q.map(f=>profile(f)[0]))].sort().join(";")==="1;1,1;1,1,1;1,1,1,1;2;3","widths");
ck(Math.max(...Q.map(f=>profile(f)[1]))===3,"depth");
ck(word("011").join("")==="1000"&&word("1").join("")==="2011","clock");
const [X,Y]=["010","11010"].map(word);
ck(image(X)===image(Y)&&profile(X)[0]===profile(Y)[0]&&parts(X)!==parts(Y),"equal marginals hostile");
const mazur={C1:[1],C2:[1,2],C3:[1,3],C4:[1,1,4],C5:[5,5],C6:[1,2,3,6],C7:[7,7,7],C8:[2,4,8,8],C9:[9,9,9],C10:[5,5,10,10],C12:[2,6,12,12],D2:[2,2,2],D4:[2,2,4,4],D6:[2,2,2,6,6,6],D8:[8,8,8,8]};
const sum=a=>a.reduce((x,y)=>x+y,0),rank=(W,m)=>sum(W.map(w=>w/gcd(w,m)));
function product(W,m) {
 let widths=[];
 for(let w of W){
  const todo=new Set(Array.from({length:w*m},(_,i)=>i));
  while(todo.size){
    let i=todo.values().next().value,k=0;
    while(todo.delete(i)){++k;i=(((i/m|0)+1)%w)*m+(i%m+1)%m;}
    widths.push(k);
  }
 }
 return widths;
}
const A=new Set(),B=new Set();
for(let [G,W] of Object.entries(mazur)){
 const N=sum(W),d2=rank(W,2),d3=rank(W,3);
 const R2=sum(W.map(w=>gcd(w,2))),R3=sum(W.filter(w=>w%2===0).map(w=>gcd(w,3))),F2=sum(W.filter(w=>2%w===0));
 for(let [m,R] of [[2,R2],[3,R3]]){let P=product(W,m);ck(sum(P)===m*N&&P.filter(w=>w%2===0).length===R,G+" packet check");}
 ck(sum(product(W,2).filter(w=>w<=2))===2*F2,G+" two laps");
 A.add([d2,d3].join());B.add([N,F2].join());log([G,N,d2,d3,R2,R3,F2].join(" "));
}
ck(A.size===15&&B.size===15,"all types");
const U=[1,1,1,1,1,1,6],V=[2,2,2,3,3];
for(let q of [2,3,5,7])for(let b=1;b<=5;b++)ck(rank(U,q**b)===rank(V,q**b),"pure clock");
ck(rank(U,6)===7&&rank(V,6)===5,"mixed clock");
function modrank(M,p){
 const A=M.map(row=>row.map(x=>x%p));let r=0;
 for(let j=0;j<A.length;j++){
   let i=r;while(i<A.length&&!A[i][j])i++;
   if(i===A.length)continue;
   [A[r],A[i]]=[A[i],A[r]];
   let u=1;while(u*A[r][j]%p!==1)u++;
   for(let k=j;k<A.length;k++)A[r][k]=A[r][k]*u%p;
   for(let i=r+1;i<A.length;i++){let v=A[i][j];for(let k=j;k<A.length;k++)A[i][k]=(A[i][k]-v*A[r][k]+p*p)%p;}
   r++;
 }
 return r;
}
for(let w=1;w<=18;w++)for(let m=1;m<=24;m++){
 const M=Array.from({length:w},(_,j)=>{let a=Array(w).fill(0);for(let k=0;k<m;k++)a[(m*j+k)%w]++;return a;});
 const g=gcd(w,m);
 for(let p of [2,3,5,7,11])ck(modrank(M,p)===w/g-+(m/g%p===0),"Smith "+[w,m,p]);
}
log("PASS: 41 Rule 30 maps, 12 images, six kernel types, all fifteen cusp-clock rows, mixed rank hostile, 2,160 modular Smith checks.");
})(console.log);
