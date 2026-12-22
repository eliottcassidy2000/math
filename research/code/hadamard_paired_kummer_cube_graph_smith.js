function pop(x){let k=0;while(x){x&=x-1;k++}return k}
function graph(m){
 let N=1<<m,edges=[];for(let v=0;v<N;v++)for(let i=0;i<m;i++)if(!(v>>i&1)){let w=v+(1<<i),parent=w-(1<<(31-Math.clz32(w)));if(parent!==v)edges.push([v,i]);}
 let cols=[];for(let S=1;S<N;S++){let i0=-1;for(let i=0;i<m;i++)if(S>>i&1){if(i0<0)i0=i;else cols.push([S,i0,i]);}}
 let A=edges.map(([v,i])=>Int32Array.from(cols,([S,j,k])=>i===k?(pop(S&v)%2?-1:1):i===j?(pop(S&v)%2?1:-1):0));
 return A;
}
function smith(A,k){
 let N=A.length,M=1<<k,rank=0,vals=[],e=0;
 for(let r of A)for(let j=0;j<N;j++)r[j]=(r[j]+M)%M;
 while(rank<N&&M>1){
 let found=false;
 for(let i=rank;i<N;i++){let j=rank;while(j<N&&!(A[i][j]&1))j++;if(j<N){[A[i],A[rank]]=[A[rank],A[i]];for(let z=0;z<N;z++)[A[z][j],A[z][rank]]=[A[z][rank],A[z][j]];found=true;break;}}
 if(!found){for(let i=rank;i<N;i++)for(let j=rank;j<N;j++)A[i][j]>>=1;M>>=1;e++;continue;}
 let p=A[rank][rank],inv=1;while(p*inv%M!==1)inv+=2;
 for(let i=rank+1;i<N;i++){let f=A[i][rank]*inv%M;if(f)for(let j=rank+1;j<N;j++)A[i][j]=(A[i][j]-f*A[rank][j])&(M-1);A[i][rank]=0;}
 vals[e]=(vals[e]||0)+1;rank++;
 }
 if(rank!==N)throw Error([N,rank,k]);
 return vals;
}
function binom(n,k){let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return x;}
let out=[];for(let m=2;m<=8;m++){let A=graph(m),vals=smith(A,m+1),want=Array.from({length:m-1},(_,e)=>(m-e-1)*binom(m,e));if(String(vals)!==String(want))throw Error("Smith");let full=Array.from({length:m},(_,e)=>(vals[e]||0)+(vals[m-1-e]||0));if(full.reduce((a,c,e)=>a+c*e,0)!==(m-1)*A.length)throw Error("degree");out.push({m,g:A.length,vals,full});}
console.log(out);