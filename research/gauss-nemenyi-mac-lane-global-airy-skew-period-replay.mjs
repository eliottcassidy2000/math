const A=(x)=>{if(!x)throw Error("assertion")};
const skew=([u0,v0,u1,v1,u2,v2])=>[
[0,-v2,-u2,-v1],[v2,0,-2*u1,-v0],
[u2,2*u1,0,u0],[v1,v0,-u0,0]];
function rank(a){let m=a.map(r=>[...r]),k=0;
for(let j=0;j<4;j++){let i=m.findIndex((r,l)=>l>=k&&r[j]!==0);if(i<0)continue;
[m[k],m[i]]=[m[i],m[k]];const p=m[k][j];
for(i=k+1;i<4;i++){const q=m[i][j];for(let l=j;l<4;l++)m[i][l]=p*m[i][l]-q*m[k][l]} k++}
return k}
let count={0:0,2:0,4:0};
for(let k=0;k<15625;k++){let v=k,R=[];for(let j=0;j<6;j++){R.push(v%5-2);v=Math.floor(v/5)}
let [u0,v0,u1,v1,u2,v2]=R,M=skew(R),p=2*u1*v1-u0*v2-v0*u2;
A(M.every((row,i)=>row.every((x,j)=>x===-M[j][i])));
let r=rank(M);A(r===(p?4:R.some(Boolean)?2:0));count[r]++}
A(rank(skew([0,0,1,0,0,0]))===2);
A(rank(skew([1,0,0,0,0,1]))===4);
const compose=([d,I,K],[e,J,H])=>[d+e,I+J,K+H+e*I];
const [a,b,c,d]=[[2,1,5],[3,-2,1],[-1,4,0],[-4,2,7]],f=compose;
const P=[f(f(f(a,b),c),d),f(f(a,f(b,c)),d),f(a,f(f(b,c),d)),f(a,f(b,f(c,d))),f(f(a,b),f(c,d))];
A(P.every(x=>x.join()===P[0].join()));
A(P[0][0]===0&&(P[0][1]!==0||P[0][2]!==0));
emit([count,P[0]]);

function emit(x) { console.log(JSON.stringify(x)); }
