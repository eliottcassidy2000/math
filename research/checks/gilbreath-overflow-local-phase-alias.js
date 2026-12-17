// Run with node. All checked observations use integer numerators.
const check=(b)=>{if(!b)throw Error("moment or report mismatch");};
let tests=0;
for(let n=1n;n<=32n;n++) {
  // h=n log 2, reads t=j log 2. Four phases in the first gap
  // have exp(-s)=6/10,7/10,8/10,9/10, all in (1/2,1).
  const c=[1n,-3n,3n,-1n], y=[6n,7n,8n,9n];
  for(let k=0n;k<=2n;k++) { check(y.reduce((v,a,i)=>v+c[i]*a**k,0n)===0n); tests++; }
  const H=2n**n;
  for(let j=0n;j<n;j++) {
    // At j=0 use the current copy, otherwise first use next period.
    const b=2n**j, P=j===0n?1n:H;
    // Profile sample multiplied by 2*100*P^2*(H-1)*(H^2-1)
    // and by 4 to cancel probability denominators.
    const values=y.map(a=>10n*a*b*P*H*(H*H-1n)-a*a*b*b*H*H*(H-1n));
    check(values.reduce((v,a,i)=>v+c[i]*a,0n)===0n); tests++;
  }
}
console.log(tests+" exact moment and sample identities");
