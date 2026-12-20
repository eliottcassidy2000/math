let admissible=0, eq=[],hi=new Map();
function gcd(a,b){return b?gcd(b,a%b):a;}
for(let m=0;m<2;m++)for(let x=1;x<=9;x++)for(let y=1;y<=9;y++)for(let z=1;z<=9;z++)for(let w=1;w<=9;w++){
const S=[m,m+x,m+x+y,m+x+y+z,m+x+y+z+w], A=S.filter(i=>i%2===0),I=S.filter(i=>i%2===1);
if(A.length!==3)continue;admissible++;
let N=BigInt((A[1]-A[0])*(A[2]-A[1])*(A[2]-A[0])*(I[1]-I[0])),D=A.reduce((n,a)=>n*BigInt(Math.abs((a-I[0])*(a-I[1]))),1n);
if(N>=2n*D){const X=[x,y,z,w].join(),Y=[w,z,y,x].join(),K=[X,Y].sort()[0],g=gcd(N,D);(N===2n*D?eq:[]).push(K);if(N>2n*D)hi.set(K,(N/g)+'/'+(D/g));}
}
const expected={"1,1,1,1":"32/9","1,1,3,1":"64/25","1,1,5,1":"576/245","1,1,7,1":"1280/567","1,1,9,1":"800/363","1,1,1,3":"32/15"};
if(eq.length||hi.size!==6||[...hi].some(([k,v])=>expected[k]!==v))throw Error(JSON.stringify({eq,hi:[...hi],admissible}));
console.log({admissible,hi:[...hi],eq});
