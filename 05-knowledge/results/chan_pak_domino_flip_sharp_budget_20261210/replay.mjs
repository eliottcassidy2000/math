function counts(A){
  const n=A.length,all=(1<<n)-1;let h=0,f=0;
  function walk(mask,last,used){
    if(mask===all){h++;f+=Number(used);return;}
    let next=(last<0?all:A[last])&~mask;
    while(next){const b=next&-next,i=31-Math.clz32(b);next^=b;walk(mask|b,i,used||(last>=0&&(last^i)===1&&last+i===1));}
  }
  walk(0,-1,false);return [h,f];
}
let comparisons=0,monotone=0;
for(let n=2;n<=6;n++){
  const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
  for(let mask=0;mask<1<<E.length;mask+=2){
    const A=Array(n).fill(0);
    for(let z=0;z<E.length;z++){let [i,j]=E[z];if(mask>>z&1)[i,j]=[j,i];A[i]|=1<<j;}
    const B=[...A];B[0]^=2;B[1]^=1;
    const [h,f]=counts(A),[h1,r]=counts(B),[h0]=counts(A.slice(2).map(a=>a>>2));
    if(r+f<2*h0||h1-h!==r-f)throw Error("budget");
    if(f===0&&r===2){if(h!==1||h1!==3)throw Error("forward");monotone++;}
    if(r===0&&f===2){if(h1!==1||h!==3)throw Error("reverse");monotone++;}
    comparisons++;
  }
}
let binary=0;
for(let m=1;m<=9;m++)for(let x=0;x<1<<(m-1);x++){
  const A=Array(m+2).fill(0);A[0]=((1<<(m+2))-1)^1;
  for(let i=2;i<m+2;i++){
    for(let j=i+1;j<m+2;j++)A[i]|=1<<j;
    if(i===2||(x>>(i-3)&1))A[i]|=2;else A[1]|=1<<i;
  }
  const [h,f]=counts(A);A[0]^=2;A[1]^=1;const [h1,r]=counts(A);
  if(f!==0||r!==2+2*x||h1-h!==r)throw Error("binary selector");
  binary++;
}
console.log({comparisons,monotone,binary});
