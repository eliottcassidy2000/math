const W=[
 [[6,1/9],[3,2/9],[0,2/9],[-3,4/9]],
 [[4,1/3],[-2,2/3]],
 [[-2,1/3],[1,2/3]],
 [[0,1]],
];
function replay(L,s){
 let H=new Float64Array(16).fill(.25);
 for(let i=0;i<L;i++){
  let G=new Float64Array(16);
  for(let q=0;q<16;q++){
   const x=q>>3,y=q>>2&1,u=q>>1&1,v=q&1;
   for(let z=0;z<2;z++)for(let w=0;w<2;w++){
    const a=W[2*y+(x^z)],b=W[2*v+(1^u^w)];
    let k=0;for(const [i,j] of a)for(const [r,t] of b)if(i===r)k+=j**s*t**(1-s);
    if(k&&((u^x)^(v^y)^(w^z))!==1)throw Error("difference recurrence");
    G[(y<<3)|(z<<2)|(v<<1)|w]+=H[q]*k/2;
   }
  }
  H=G;
 }
 const result=H.reduce((a,b)=>a+b,0);
 const R=((2/9)**s+(2/9)**(1-s)+(2/3)**s*(1/3)**(1-s)+(1/3)**s*(2/3)**(1-s))/4;
 const counts=[0,0,0];for(let i=0;i<L;i++)counts[i%3]++;
 const part=counts.map(x=>R**x).reduce((a,b)=>a+b,0);
 if(result<part*(1-1e-10)||result>part+R**Math.floor(L/3)+1e-10)throw Error("pressure envelope");
 if(s===.5&&Math.abs(result-part-R**L)>1e-10)throw Error("Hellinger law");
}
for(let L=1;L<=120;L++)for(const s of [.1,.25,.5,.75,.9])replay(L,s);
console.log("600 paired-transfer checks");
