// Node.js or a standalone JS runtime. Exact integer check of weighted monomial clocks.
function choose(n,k) {
  let a=1;
  for(let i=1;i<=k;i++) a=a*(n+1-i)/i;
  return a;
}
const pow = (a,n)=>BigInt(a)**BigInt(n);
let checked=0;
for(let m=2;m<=9;m++) {
  const L=2*m, R=3*(2**m-1);
  for(let k=1;k<=15;k++) {
    const mom=[Array(m+1).fill(0n),Array(m+1).fill(0n)];
    for(let s=1;s<=m;s++) for(let side=0;side<2;side++) {
      const tilted = ((m-s)%2===side);
      const w=tilted?[L-2*s,L+s,L+s]:[L,L,L];
      if(w.some(v=>v<0)) throw Error("negative mark weight");
      for(let j=0;j<3;j++) {
        let z=0;
        for(let r=0;r<k;r++) z+=w[(j+r)%3];
        for(let d=0;d<=m;d++) mom[side][d]+=BigInt(choose(m,s))*pow(z-k*L,d);
      }
    }
    const factorial=Array.from({length:m},(_,i)=>BigInt(i+1)).reduce((x,y)=>x*y,1n);
    if(mom.some(x=>x[0]!==BigInt(R))) throw Error("rank");
    for(let d=0;d<m;d++) if(mom[0][d]!==mom[1][d]) throw Error("lower moment");
    let sign=k%3===0?0:k%3===1?1:(-1)**m;
    if(mom[0][m]-mom[1][m]!==BigInt(sign)*(pow(-2,m)+2n)*factorial) throw Error("first visible moment");
    checked++;
  }
}
for(let m=3;m<=9;m+=2) {
  const compare=(a,b)=>2n*a**BigInt(2*m)-(a+b)**BigInt(m)*b**BigInt(m);
  if(compare(1n,1n)>=0n || compare(2n,1n)<=0n) throw Error("crossing bracket");
}
console.log({checked,crossingBrackets:4});
