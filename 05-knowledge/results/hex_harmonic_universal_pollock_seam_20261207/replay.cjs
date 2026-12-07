function H(rows){let n=rows.length,F=(1<<n)-1,d=Array((F+1)*n).fill(0);for(let v=0;v<n;v++)d[(1<<v)*n+v]=1;for(let s=1;s<=F;s++)for(let b=s;b;b&=b-1){let v=31-Math.clz32(b&-b),q=d[s*n+v];for(let z=rows[v]&~s;z;z&=z-1)d[(s|(z&-z))*n+31-Math.clz32(z&-z)]+=q;}return d.slice(F*n).reduce((a,b)=>a+b,0);}
function core(a,b){let r=Array(6).fill(0);for(let i=0;i<3;i++){r[i]|=1<<((i+a+3)%3);r[i+3]|=1<<(3+(i+b+3)%3);for(let j=0;j<3;j++)if(i===j)r[i]|=1<<(3+j);else r[j+3]|=1<<i;}return r;}
function pair(r,i,j){let s=r.map((w,x)=>w|((+(x!==i))<<6)|((+(x!==j))<<7));return H([...s,(1<<i)|(1<<7),1<<j]);}
function check(a,b){if(a!==b)throw Error(a+" != "+b);}
const R=core(1,-1),S=core(-1,1),C=[[0,-1,1],[1,0,-1],[-1,1,0]];
for(let i=0;i<6;i++)for(let j=0;j<6;j++)check(pair(R,i,j)-pair(S,i,j),8*(j<3?1:-1)*C[i%3][j%3]);
check(H(R),45);check(H(S),45);
const O=n=>(2*n*n*n+n)/3;const T=n=>n*(n+1)*(n+2)/6;
const funcs=[T,O,n=>n**3,n=>n*(5*n*n-5*n+2)/2,n=>n*(9*n*n-9*n+2)/2];
const val=(f,row)=>row.reduce((q,x)=>q+f(x),0);
for(let c=2;c<=30;c++)for(let t=0;t<=20;t++){
 let g=c%2?2:1,a=(c-1)/g,b=(c+1)/g;
 let X=[a*t,b*t+c+1,(a+b)*t+c],Y=[a*t+c,b*t+1,(a+b)*t+c+1];
 for(let f of funcs)check(val(f,Y)-val(f,X),1);
 check(val(O,[t+1,t+1,2*t+9])-val(O,[t,t+6,2*t+8]),1);
}
console.log("36 harmonic contacts and universal Platonic seams checked");
