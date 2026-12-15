const add=(x,y)=>{let a=0,p=1;for(let j=0;j<3;j++,p*=3){a+=(x%3+y%3)%3*p;x=Math.floor(x/3);y=Math.floor(y/3);}return a;};
const mul=(x,y)=>{const d=z=>[z%3,Math.floor(z/3)%3,Math.floor(z/9)];const a=d(x),b=d(y),c=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]+=a[i]*b[j];for(let i=4;i>=3;i--){c[i-2]+=c[i];c[i-3]+=c[i];}return c[0]%3+3*(c[1]%3)+9*(c[2]%3);};
const pow=(x,k)=>{let y=1;while(k--)y=mul(y,x);return y;};const tr=x=>add(add(x,pow(x,3)),pow(x,9));let c=[0,0],lam=[];
for(let l=1;l<27;l++)if(tr(l)===1){let z=0;for(let x=1;x<27;x++)if(tr(mul(l,x))===0&&tr(mul(l,mul(x,x)))===0)z++;const idx=z?1:0;if(z!==4*idx)throw Error("point count");if(idx!==(pow(l,13)===2?1:0))throw Error("discriminant");c[idx]++;lam.push([l,idx]);}
if(c[0]!==3||c[1]!==6)throw Error("fiber");console.log({c,lam});
