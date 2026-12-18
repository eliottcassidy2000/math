function primes(x){let q=[];for(let d=2;d*d<=x;d++)if(x%d===0){q.push(d);while(x%d===0)x/=d;}if(x>1)q.push(x);return q;}
function parity(x,y){let z=0;for(const i of x)if((i&y)===i)z^=1;return z;}
function solve(n,k){
 let L=Array.from({length:n-2*k},(_,j)=>j+k);
 const fac=Array.from({length:n},(_,i)=>[primes(2*i+1),primes(i+1)]);
 for(;;){const all=[new Map(),new Map()];
  for(const i of L)fac[i].forEach((a,j)=>a.forEach(p=>all[j].set(p,(all[j].get(p)||0)+1)));
  const M=L.filter(i=>fac[i].every((a,j)=>a.every(p=>all[j].get(p)>1)));
  if(M.length===L.length)break;L=M;
 }
 if(L.length>22)return {over:L.length};
 let m=new Map(),result;
 const full=N=>N.reduce((p,i)=>p*BigInt(4*i+2),1n);
 function rec(j,p,q,x,z){
 if(j<L.length){const i=L[j]; rec(j+1,p,q,x,z); x.push(i);rec(j+1,p*BigInt(4*i+2),q*BigInt(4*i+4),x,z^+((i&(n-1))===i));x.pop();return;}
 if(result)return;
 const key=p+":"+q+":"+z, y=m.get(key);if(y&&parity(x,n)!==parity(y,n)){result={n,k,A:[...x],B:y,p:String(p),q:String(q),eligible:L.length};}else if(!y)m.set(key,[...x]);
 }
 rec(0,1n,1n,[],0);
 return result??{eligible:L.length};
}
function check(x){if(!x)throw new Error("failed");}
for(let n=8;n<35;n++){const o=solve(n,3);check(!o.A&&!o.over);}
const o=solve(35,3);check(JSON.stringify(o.A)==="[3,13,19]"&&JSON.stringify(o.B)==="[4,6,31]");
const A=o.A.concat(1,33,34),B=o.B.concat(1,33,34);
function read(s,a){return s.reduce((p,i)=>p*BigInt(4*i+a),1n);}
function edge(S,n,rev=false){let t=Array.from({length:n},(_,i)=>+S.includes(rev?n-1-i:i)),s=[];while(t.length){s.push(t[0]);t=t.slice(1).map((v,i)=>v^t[i]);}return s;}
for(const a of [2,4])check(read(A,a)===read(B,a));
for(const S of [A,B]){check(edge(S,35).slice(0,3).join()==="0,1,0");check(edge(S,35,true).slice(0,3).join()==="1,0,1");check(edge(S,35)[34]===1);}
check(edge(A,36)[35]===0&&edge(B,36)[35]===1);
for(let n=1;n<=42;n++){
 const M=Array.from({length:n},(_,j)=>Array.from({length:n},(_,i)=>+((i&(n+j))===i)));
 for(let k=0;k<n;k++){const j=M.findIndex((r,j)=>j>=k&&r[k]);check(j>=k);[M[j],M[k]]=[M[k],M[j]];for(let p=k+1;p<n;p++)if(M[p][k])for(let e=k;e<n;e++)M[p][e]^=M[k][e];}
}
