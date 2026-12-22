function pop(x){let s=0;while(x){s++;x&=x-1}return s}
function dual(k,chi=null){
 let p=k+1,N=chi===null?1<<k:2,sigma=[0],full=0;for(let j=0;j<k;j++){full^=1<<j;sigma.push(chi===null?full:pop(full&chi)%2)}
 let edges=[];for(let j=0;j<p;j++)for(let v=0;v<N;v++)edges.push([v,N+(v^sigma[j])]);
 let par=Array.from({length:2*N},(_,i)=>i);function find(i){while(par[i]!==i)i=par[i];return i;}
 let tree=Array.from({length:2*N},()=>[]),nt=[],idx=new Int32Array(edges.length).fill(-1);
 for(let i=0;i<edges.length;i++){let [v,w]=edges[i],a=find(v),b=find(w);if(a===b){idx[i]=nt.length;nt.push(i)}else{par[a]=b;tree[v].push([w,i,1]);tree[w].push([v,i,-1]);}}
 function cycle(id){let [a,b]=edges[id],path=[[id,1]],stack=[[b,-1,[]]];while(stack.length){let [v,prev,z]=stack.pop();if(v===a)return path.concat(z);for(let [u,e,s] of tree[v])if(u!==prev)stack.push([u,v,z.concat([[e,s]])]);}throw Error("tree");}
 return {p,N,sigma,edges,nt,idx,cycle}
}
function matrix(k){let g=dual(k),{p,N,sigma,nt,idx}=g,cols=[];
 function coord(a){let c=new Int32Array(nt.length);for(let [j,s] of a)if(idx[j]>=0)c[idx[j]]+=s;return c}
 for(let j=0;j<p;j++){let l=(j+1)%p,h=sigma[j]^sigma[l];for(let v=0;v<N;v++)if(v<(v^h))cols.push(coord([[j*N+v,1],[l*N+(v^h),-1],[j*N+(v^h),1],[l*N+v,-1]]));}
 for(let chi=1;chi<N;chi++){
 let q=dual(k,chi);for(let e of q.nt){let a=[];for(let [z,s] of q.cycle(e)){let j=z>>1,u=z&1;for(let v=0;v<N;v++)if(pop(v&chi)%2===u)a.push([j*N+v,s]);}cols.push(coord(a));}
 }
 return Array.from({length:nt.length},(_,i)=>Int32Array.from(cols,c=>c[i]));
}
function smith(A,k){let N=A.length,C=A[0].length,M=1<<k,rank=0,vals=[],e=0;
for(let r of A)for(let j=0;j<C;j++)r[j]=(r[j]+M)%M;
while(rank<N&&M>1){
 let found=false;for(let i=rank;i<N;i++){let j=rank;while(j<C&&!(A[i][j]&1))j++;if(j<C){[A[i],A[rank]]=[A[rank],A[i]];for(let z=0;z<N;z++)[A[z][j],A[z][rank]]=[A[z][rank],A[z][j]];found=true;break;}}
 if(!found){for(let i=rank;i<N;i++)for(let j=rank;j<C;j++)A[i][j]>>=1;M>>=1;e++;continue;}
 let p=A[rank][rank],inv=1;while(p*inv%M!==1)inv+=2;
 for(let i=rank+1;i<N;i++){let f=A[i][rank]*inv%M;if(f)for(let j=rank+1;j<C;j++)A[i][j]=(A[i][j]-f*A[rank][j])&(M-1);A[i][rank]=0;}
 vals[e]=(vals[e]||0)+1;rank++;
}
if(rank!==N)throw Error([N,rank,k]);return vals;}
let out=[];for(let k=2;k<=6;k++){let A=matrix(k),vals=smith(A,k+1);let degree=vals.reduce((a,c,i)=>a+c*i,0),expected=(k-1)*(1+(k-3)*2**(k-2));if(degree!==expected)throw Error("polarization degree");if(k===5&&String(vals)!=="95,9,16,9")throw Error("genus 17");out.push({k,rows:A.length,cols:A[0].length,vals,logDegree:degree,expected});}
console.log(out);