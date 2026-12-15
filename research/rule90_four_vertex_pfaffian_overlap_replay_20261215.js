const det=(h,v,m)=>((v?-1:1)-(h^m?-1:1)+(h?-1:1))**2;
const perms=[];
function rec(p){
  if(p.length===4){perms.push(p);return}
  for(let i=0;i<4;i++)if(!p.includes(i))rec([...p,i]);
}
rec([]);
const determinant=A=>perms.reduce((s,p)=>{
  let z=1;for(let i=0;i<4;i++){
    z*=A[i][p[i]];
    for(let j=0;j<i;j++)if(p[j]>p[i])z=-z;
  }
  return s+z;
},0);
let checks=0;
for(let bits=0;bits<16;bits++){
  const [a,b,c,d]=[0,1,2,3].map(j=>bits>>j&1);
  const h=a^b,v=a^c,m=a^b^c^d;
  for(let mask=0;mask<8;mask++){
    const A=Array.from({length:4},()=>Array(4).fill(0));
    for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
      const bit=(i===0?0:i===1&&j===2?h:i===1?h^m:v) ^ (mask>>i&1) ^ (mask>>j&1);
      A[i][j]=bit?-1:1; A[j][i]=-A[i][j];
    }
    const d=determinant(A);
    if(d!==det(h,v,m))throw Error("first");
    A[2][3]*=-1; A[3][2]*=-1;
    if((d+determinant(A)-2)/8!==m)throw Error("mixed bit");
    checks++;
  }
}
console.log(checks);
