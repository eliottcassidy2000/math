// Node.js: complete small aliquot fibres and literal path counts.
function check(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify({a,b}));}
function aliquot(n){
 if(n<=1)return 0;
 let s=1;
 for(let d=2;d*d<=n;d++)if(n%d===0)s+=d+(d*d===n?0:n/d);
 return s;
}
for(const [m,targets] of [[8,[10,49]],[11,[21]],[20,[34,361]],[21,[18,51,91]],[22,[20,38]]]){
 const f=[];
 for(let n=1;n<=(m-1)**2;n++)if(aliquot(n)===m)f.push(n);
 check(f,targets);
}
check([aliquot(19**2),aliquot(37**2),aliquot(20)-1,aliquot(38)-1],[20,38,21,21]);
check([aliquot(380),aliquot(3*457),aliquot(21*39)],[460,461,637]);
function H(A){
 const n=A.length,dp=Array.from({length:1<<n},()=>new Int32Array(n));
 for(let i=0;i<n;i++)dp[1<<i][i]=1;
 for(let x=1;x<1<<n;x++)for(let i=0;i<n;i++)if(dp[x][i])
   for(let j=0;j<n;j++)if(!(x>>j&1)&&(A[i]>>j&1))dp[x|1<<j][j]+=dp[x][i];
 return dp.at(-1).reduce((a,b)=>a+b,0);
}
function walk(A,x=[],todo=[...Array(A.length).keys()],out=[]){
 if(!todo.length)out.push(x);
 for(const y of todo)if(!x.length||(A[x.at(-1)]>>y&1))walk(A,[...x,y],todo.filter(z=>z!==y),out);
 return out;
}
const G=["011110","001111","000111","100011","000001","100000"]
 .map(r=>[...r].reduce((s,d,i)=>s+(d==="1"?1<<i:0),0));
const counts=[];
for(const remove15 of [0,1])for(const add03 of [0,1]){
 let A=[...G];
 if(remove15)A[1]^=1<<5;
 if(!add03)A[0]^=1<<3;
 counts.push(H(A));
}
check(counts,[19,21,18,20]);
const paths=walk(G);
const used=(a,b)=>paths.filter(x=>x.some((v,i)=>v===a&&x[i+1]===b)).map(w=>w.join("")).sort();
check([used(0,3),used(1,5)],[["124503","125034"],["150234"]]);
check(H([24,117,121,114,96,65,1]),35);
function T(n){return [...Array(n).keys()].map(i=>((1<<n)-1)^((1<<(i+1))-1))}
for(let a=1;a<=9;a++){
 let A=T(a+2);A[0]^=1<<(a+1);A[a+1]^=1;
 check(H(A),2**a+1);
 if(a>=3){
   let B=T(a+3),k=a+1,i=Math.floor(k/2);
   for(const j of [i,k+1-i,k+1]){B[0]^=1<<j;B[j]^=1;}
   check(H(B),2**(a+1)-1);
 }
}
console.log("Aliquot fibres, one-arc counts, and both deficiency rails passed.");
