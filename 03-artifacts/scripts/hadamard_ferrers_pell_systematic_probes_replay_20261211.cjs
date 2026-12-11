const assert=require("node:assert/strict");
let b=[1,3];while(b.length<=9)b.push(2*b.at(-1)+b.at(-2));
function product(k,mask){
  let v=Array(b[k]).fill(1);
  for(let i=1;i<=k;i++){
    const d=b[i],a=(mask>>(i-1)&1)?d-b[i-1]:b[i-1],w=Array(v.length+d).fill(0);
    v.forEach((x,p)=>{w[p]+=x;w[p+a]-=x;w[p+d]+=x;});v=w;
  }
  return v;
}
let count=0,readings=0;
for(let k=1;k<=8;k++){
  let seen=new Set();
  for(let mask=0;mask<1<<k;mask++){
    const v=product(k,mask),reflected=product(k,mask^((1<<k)-1));
    let residues=Array(b[k]).fill(0);
    v.forEach((x,i)=>{assert(x===0||x===1);residues[i%b[k]]+=x;});
    assert(residues.every(x=>x===1));
    assert.equal(v.length,(b[k+1]+3*b[k]-4)/2);
    assert(!seen.has(v.join("")));seen.add(v.join(""));
    for(let i=0;i<k;i++){
      const bit=mask>>i&1;assert.equal(v[b[i]],bit);
      assert.equal(v[v.length-1-b[i]],1-bit);
      assert.equal(reflected[b[i]],1-bit);readings+=2;
    }
    count++;
  }
}
console.log({count,readings});
