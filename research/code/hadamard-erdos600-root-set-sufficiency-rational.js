// Exact integer determinant replay; probabilities share a denominator.
const run=()=>{
function det(M){let n=M.length;if(!n)return 1n;let A=M.map(r=>r.slice()),d=1n,s=1n;for(let k=0;k<n-1;k++){if(A[k][k]===0n){let j=k+1;while(j<n&&A[j][k]===0n)j++;if(j===n)return 0n;[A[k],A[j]]=[A[j],A[k]];s=-s}let p=A[k][k];for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)A[i][j]=(A[i][j]*p-A[i][k]*A[k][j])/d;for(let i=k+1;i<n;i++)A[i][k]=0n;d=p}return s*A[n-1][n-1]}
let reports=[];for(const n of [4,6,8,10]){let D=BigInt(24*n),c=D/8n;function law(b, signs){let K=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>(i===j?c:0n)+(D-c)/BigInt(n)+(b-c)*BigInt(signs[i]*signs[j])/BigInt(n)));let p=[];for(let m=0;m<(1<<n);m++){// exact events det(row K if selected, row I-K otherwise), scaled; sign canonical
let A=K.map((r,i)=>r.map((v,j)=>(m>>i)&1?v:(i===j?D:0n)-v));let d=det(A);if(d<0n)throw Error("negative");p.push(d)}if(p.reduce((a,b)=>a+b,0n)!==D**BigInt(n))throw Error("mass");return p}
let s=Array.from({length:n},(_,i)=>i<n/2?1:-1),v=s.slice();v[0]=-1;v[n/2]=1;
let A=law(D/3n,s),B=law(D/2n,s),Brot=law(D/2n,v);
function stats(B){let sum=0n,counts={};for(let i=0;i<A.length;i++){let diff=B[i]-A[i];sum+=diff<0n?-diff:diff;let x=0,y=0;for(let k=0;k<n;k++)if(i&(1<<k)){if(k<n/2)x++;else y++}let key=x+","+y;counts[key]=(counts[key]??0n)+diff}let t=Object.values(counts).reduce((a,b)=>a+(b<0n?-b:b),0n);return {equal:sum===t,full:Number(sum)/Number(2n*D**BigInt(n)),counts:Number(t)/Number(2n*D**BigInt(n))}}
reports.push({n,aligned:stats(B),rotated:stats(Brot)})}return reports};
const r=run(); for(const x of r){if(!x.aligned.equal||x.rotated.equal)throw Error(JSON.stringify(x));}
console.log(JSON.stringify(r,null,2));
