function H(A){
 const n=A.length, F=1<<n, D=new Float64Array(F*n);
 for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let s=1;s<F;s++){
 let r=s;while(r){let b=r&-r;r^=b;let i=31-Math.clz32(b),v=D[s*n+i];if(!v)continue;
 let z=A[i]&~s;while(z){let c=z&-z;z^=c;D[(s+c)*n+31-Math.clz32(c)]+=v}
 }}
 let h=0;for(let i=0;i<n;i++)h+=D[(F-1)*n+i];return h;
}
function clone(A,v,m){
const n=A.length;let names=Array.from({length:n},(_,i)=>i);
for(let j=1;j<m;j++)names.push(v);
return names.map((a,i)=>names.reduce((s,b,j)=> i===j?s:((a===b?i<j:(A[a]>>b)&1)?s+(1<<j):s),0))
}
const L=[824,713,835,356,206,534,417,557,178,344];
const R=[184,169,531,468,706,796,295,612,151,331];
const G=L.map((x,i)=>x^R[i]);
const N=G.map(x=>Array.from({length:10},(_,i)=>i).filter(i=>x>>i&1));
const cards=N.map(S=>S.map((i,j)=>[i,(1<<S[(j+1)%3])+(1<<S[(j+2)%3])]));

function ends(A){
 const n=A.length, F=1<<n, D=new Float64Array(F*n);
 for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let s=1;s<F;s++){
 let r=s;while(r){let b=r&-r;r^=b;let i=31-Math.clz32(b),v=D[s*n+i];if(!v)continue;
 let z=A[i]&~s;while(z){let c=z&-z;z^=c;D[(s+c)*n+31-Math.clz32(c)]+=v}
 }}
 return D;
}
function attach(A,x){
 const n=A.length;return [...A.map((v,i)=>v+((x>>i&1)?0:1<<n)),x]
}
function profile(A){
 const n=A.length,F=(1<<n)-1,D=ends(A),E=ends(A.map((v,i)=>v^F^(1<<i)));
 const C=Array.from({length:n},()=>new Float64Array(n));
 for(let s=1;s<F;s++){for(let i=0;i<n;i++)if(s>>i&1){const d=D[s*n+i];if(d)for(let j=0;j<n;j++)if(!(s>>j&1))C[i][j]+=d*E[(F^s)*n+j]}}
 return (x)=>{let h=0;for(let i=0;i<n;i++){if(x>>i&1)h+=E[F*n+i];else{h+=D[F*n+i];for(let j=0;j<n;j++)if(x>>j&1)h+=C[i][j]}}return h};
}


function board(mask,x,reverse=false){
 const A=L.slice();for(let c=0;c<10;c++)if(mask>>c&1)for(const [i,v] of cards[c])A[i]^=v;
 return attach(reverse?A.map((a,i)=>a^G[i]):A,x)
}
function expect(b,t){if(!b)throw Error(t)}
const boards=[board(65,511),board(65,1022,true),...([877,331,841].map(t=>board(t,128)))];
const want=[41435,41437,40321,40323,40325], B=[24556,24556,23692,23692,23692];
for(let i=0;i<boards.length;i++)for(let m=1;m<=4;m++){
 const h=H(clone(boards[i],10,m));
 expect(h===want[i]+(2**m-2)*B[i],"Hamiltonian count")
}
for(let i=0;i<10;i++)expect((boards[0][i]^boards[1][i])%1024===G[i],"Petersen support");
const seen=new Set();
function cycles(path){
 if(path.length===6){
    if((G[path[0]]>>path.at(-1))&1)seen.add(path.slice().sort((a,b)=>a-b).join(","));
    return;
 }
 for(const i of N[path.at(-1)])if(!path.includes(i))cycles([...path,i])
}
for(let i=0;i<10;i++)cycles([i]);
expect(seen.size===10,"hexagon inventory");
console.log({HamiltonianChecks:20,PetersenHexagons:seen.size});
