// Count good four-planes via their dual two-plane frames in F_2^6.
for (const s of [1,2,3]) {
  let good=0, radical=0, bases=0;
  for(let u=1;u<64;u++){
    if((u&((1<<(2*s))-1))===0)radical++;
    for(let v=1;v<64;v++)if(u!==v){
      bases++;
      let b=0;
      for(let i=0;i<s;i++)b^=(((u>>(2*i))&(v>>(2*i+1)))^((u>>(2*i+1))&(v>>(2*i))))&1;
      good+=b;
    }
  }
  if(bases!==6*651 || good!==6*[256,320,336][s-1] || radical!==2**(6-2*s)-1)throw Error("wrong enumeration");
  console.log(s,good/6,bases/6);
}
