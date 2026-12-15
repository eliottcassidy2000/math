function pop(x){let n=0;while(x){x&=x-1;n++}return n}
for(let k=1;k<=4;k++){const vs=Array.from({length:1<<(2*k+1)},(_,i)=>i).filter(x=>pop(x)===k),M=vs.map(x=>vs.flatMap((y,j)=>(x&y)?[]:[j]));for(let i=0;i<vs.length;i++){let D=Array(vs.length).fill(-1),Q=[i];D[i]=0;for(const x of Q)for(const j of M[x])if(D[j]<0){D[j]=D[x]+1;Q.push(j);}for(let j=0;j<vs.length;j++){let s=pop(vs[i]&vs[j]);if(D[j]!==Math.min(2*(k-s),2*s+1))throw Error([k,i,j]);}}}
const det=(a,b)=>a[0]*b[1]-a[1]*b[0];let ct=0;
for(let m=2;m<=100;m++)for(let n=1;n<m;n++){let a=m,b=n;while(b)[a,b]=[b,a%b];if(a!==1||(m+n)%2===0)continue;const P=[m,n],A=[2*m-n,m],B=[2*m+n,m],C=[m+2*n,n];if(det(A,B)!==-2*m*n||det(A,C)!==-(m*m+n*n)||det(B,C)!==-(m*m-n*n)||det(P,A)*det(B,C)-det(P,B)*det(A,C)+det(P,C)*det(A,B)!==0)throw Error([m,n]);ct++;}
console.log("All distances for odd graphs k=1..4; "+ct+" primitive marked tetrahedra");
