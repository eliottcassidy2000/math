// e=2: Zeta^2=-1-Zeta.
const basis=[[1,0],[0,1],[-1,-1]];
function tower(x,y,K){
 const rows=[null,[5,0]],schedule=[];
 for(let k=2;k<=K;k++){
  const [a,b]=rows[k-1], s=2**(k-1), u=(x-a)/s,v=(y-b)/s;
  if(!Number.isInteger(u)||!Number.isInteger(v))throw Error("old digit");
  const banks=[], digits=[v&1,u&1,(u^v)&1];
  for(let j=0;j<3;j++)if(digits[j])banks.push(j);
  if(banks.length>2||banks.length%2)throw Error("bin capacity");
  while(banks.length<2)banks.push(0);
  schedule[k]=banks;
  rows[k]=[a+s*(basis[banks[0]][0]+basis[banks[1]][0]),b+s*(basis[banks[0]][1]+basis[banks[1]][1])];
  if((rows[k][0]-x)%(2*s)||(rows[k][1]-y)%(2*s))throw Error("digit");
  let c=1,d=0;
  for(let m=0;m<2**(k+1);m++){
   const lev=31-Math.clz32(m);
   const j=lev>=2?schedule[lev][m&1]:0;
   c+=basis[j][0];d+=basis[j][1];
  }
  if(c!==rows[k][0]||d!==rows[k][1])throw Error("physical enumeration");
 }
}
let total=0;
for(let x=1;x<128;x+=2)for(let y=0;y<128;y+=2){tower(x,y,7);total++;}
console.log({total});
