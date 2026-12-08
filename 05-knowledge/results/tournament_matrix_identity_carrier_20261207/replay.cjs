function cert(words,w,mod=0){
 let d=w.length,n=d+1,k=Math.max(...words.flatMap(([s])=>s.split("").map(Number)))+1;
 let total=0;
 for(let m=0;m<1<<d;m++){
  let A=Array.from({length:k},()=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i<j))));
  let sign=1;for(let j=0;j<d;j++){let t=m>>j&1;if(!t)sign=-sign;A[+w[j]][j][j+1]=t;A[+w[j]][j+1][j]=1-t;}
  let v=0;for(let [s,c] of words){let a=Array(n).fill(0);a[0]=1;for(let x of s)a=a.map((_,j)=>a.reduce((q,v,i)=>q+v*A[+x][i][j],0));v+=a[d]*c;}total+=sign*v;
 }
 let val=words.filter(([s,c])=>s===w).reduce((a,[s,c])=>a+c,0);if(mod?(total-val)%mod:total!==val)throw Error("finite difference");
 return total;
}
function det(r){
 let a=r.map(s=>s.map(BigInt));let p=1n,sign=1n;
 for(let k=0;k<a.length-1;k++){if(!a[k][k]){let j=a.findIndex((v,i)=>i>k&&v[k]);if(j<0)return 0n;[a[j],a[k]]=[a[k],a[j]];sign=-sign;}let q=a[k][k];for(let i=k+1;i<a.length;i++){for(let j=k+1;j<a.length;j++)a[i][j]=(q*a[i][j]-a[i][k]*a[k][j])/p;a[i][k]=0n;}p=q;}
 return sign*a.at(-1).at(-1);
}
function transfer(){
 let A=[[2,-1],[5,3]],B=[[7,1],[0,-4]],C=[[3,2],[-1,5]],F=[A,B,C];
 function mm(a,b){return a.map(row=>b[0].map((_,j)=>row.reduce((q,x,i)=>q+x*b[i][j],0)));}
 let G=mm(mm(A,B),C),L=Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>((i>>1)+1)%3===(j>>1)?F[i>>1][i%2][j%2]:0));
 for(let t of [-2,-1,0,1,2]){let a=L.map((r,i)=>r.map((v,j)=>+(i===j)-t*v)),b=G.map((r,i)=>r.map((v,j)=>+(i===j)-t**3*v));if(det(a)!==det(b))throw Error("closed relay");}
 return G;
}
function markAdj(kind){
 let p=[];if(kind==="P"){for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)p.push((1<<i)|(1<<j));return p.map(a=>p.map(b=>+( (a&b)===0))); }
 let n=50,r=Array.from({length:n},()=>Array(n).fill(0));function e(i,j){r[i][j]=r[j][i]=1;}
 for(let a=0;a<5;a++)for(let x=0;x<5;x++){e(5*a+x,5*a+(x+1)%5);e(25+5*a+x,25+5*a+(x+2)%5);for(let b=0;b<5;b++)e(5*a+x,25+5*b+(x+a*b)%5);}return r;
}
function mm(a,b){return a.map(r=>b[0].map((_,j)=>r.reduce((v,w,i)=>v+w*b[i][j],0)));}
function subI(r,e){return r.map((a,i)=>a.map((b,j)=>b-(i===j?e:0)));}
function rank(a,mod=101){
 a=a.map(r=>r.map(x=>(x%mod+mod)%mod));let z=0;
 for(let j=0;j<a[0].length;j++){let k=a.findIndex((r,i)=>i>=z&&r[j]);if(k<0)continue;[a[k],a[z]]=[a[z],a[k]];let q=1;while(q*a[z][j]%mod!=1)q++;a[z]=a[z].map(x=>x*q%mod);
 for(let i=z+1;i<a.length;i++)if(a[i][j]){let d=a[i][j];a[i]=a[i].map((x,k)=>(x-d*a[z][k]+mod*mod)%mod);}
 z++;}return z;
}
function marks(kind){
 let A=markAdj(kind), n=A.length,[d,r,s,R,S]=kind==="P"?[3,1,-2,5,4]:[7,2,-3,28,21],
 P=mm(subI(A,d),subI(A,s)),Q=mm(subI(A,d),subI(A,r)),m=Math.max(R,S);let v=91, rand=()=>{v=(1664525*v+1013904223)>>>0;return v;};
 for(let k=0;k<1000;k++){let X=[...Array(n).keys()];for(let i=n-1;i>0;i--){let j=rand()%(i+1);[X[i],X[j]]=[X[j],X[i]];}let a=X.slice(0,m).sort((a,b)=>a-b);
 let x=rank(P.map(r=>a.map(i=>r[i]))),y=rank(Q.map(r=>a.map(i=>r[i])));if(x===R&&y===S)return {kind,a,ranks:[x,y]};}
 throw Error("no marks");
}
function H(rows){let n=rows.length,F=(1<<n)-1,d=Array((F+1)*n).fill(0);for(let v=0;v<n;v++)d[(1<<v)*n+v]=1;for(let s=1;s<=F;s++)for(let b=s;b;b&=b-1){let v=31-Math.clz32(b&-b),q=d[s*n+v];for(let z=rows[v]&~s;z;z&=z-1)d[(s|(z&-z))*n+31-Math.clz32(z&-z)]+=q;}return d.slice(F*n).reduce((a,b)=>a+b,0);}
function pow2(n,S){let v=Array(n).fill(0);for(let a of S)for(let b of S)v[(a+b)%n]++;return v;}
function circ(n,S){return Array.from({length:n},(_,i)=>S.reduce((a,s)=>a|(1<<((i+s)%n)),0));}
function sheet(n,S,b){let rows=Array.from({length:n+1},(_,i)=>i<n?1<<(i+1):0);let set=new Set(S);
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(set.has(((b?i-j:j-i)+n)%n))rows[j+1]|=1<<i;else rows[i]|=1<<(j+1);
return rows;}
function countSquares(n){let h=new Map();for(let m=0;m<1<<n;m++){let S=Array.from({length:n},(_,i)=>i).filter(i=>m>>i&1),s=pow2(n,S).join(",");if(!h.has(s))h.set(s,new Set());h.get(s).add(m);}
let p=n/2,F=(1<<n)-1;
for(let h0 of h.values())for(let m of h0){let t=(m>>p)|((m&((1<<p)-1))<<p),e=new Set([m,t]);if(m.toString(2).split("1").length-1===p){e.add(F^m);e.add(F^t);}if(e.size!==h0.size||[...e].some(x=>!h0.has(x)))throw Error("square fiber");}
return h.size;
}
console.log(JSON.stringify({finiteDifference:cert([["012",5],["201",7],["02",2],["",9]],"012"),modTwoDifference:cert([["0110",13],["1010",5],["0001",7],["11",-1]],"0110",2),closedTransfer:transfer(),marks:["P","H"].map(marks),squareCounts:[6,10,14].map(countSquares),eight:[[2,3,4,6],[1,3,4,5]].map(S=>[pow2(8,S),H(circ(8,S)),H(sheet(8,S,0)),H(sheet(8,S,1))])}));