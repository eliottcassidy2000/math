# The least selecting prime at order 354 is 106,294,873,417

The [exact alphabet census](https://github.com/eliottcassidy2000/math/blob/9d385c91202ec0a144d423f507f3f8fb1a96aa51/research/gilbreath-four-pin-product10000-exact-cyclic-and-kummer-minima.md) reduces the order-354 search to four coefficient rows, up to unit scaling. [Riemann's explicit witness](https://github.com/eliottcassidy2000/math/blob/6c8ad241186299fc0a632be7a06a1b0baa8b40b5/research/riemann-gilbreath-four-pin-order354-explicit-selecting-prime.md) is also **the least selecting prime at this order**. This does not minimize the prime when larger report orders are permitted.

Write P=354k+1 and L_a=a^k mod P. The target is L_a=g^{c_a} for a primitive order-354 root g and a row c in the census. If c has gcd one with 354, coefficients d with Σ d_a c_a=1 modulo 354 recover g as ∏ L_a^{d_a}. Thus no search over generators or prime-field discrete logarithms is necessary. The four candidate rows have gcd one.

If c starts with 3, its parity is (1,1,0,0); quadratic reciprocity requires k=1 mod 4, (5/P)=(7/P)=1. If c starts with 6 its parity is (0,0,1,1) and requires k=0 mod 4, (5/P)=(7/P)=−1. The k restrictions follow already from (2/P),(3/P) and P=354k+1. The first two rows also require L_2^118=1 and L_3=L_2^83; the latter two require L_2^59=1 and L_3^118≠1. These are necessary filters only; the complete four equations and generator order are checked at the end.

A segmented sieve over k≤300268004 excludes composites using the exact progression congruences for primes p≤sqrt(P). The quadratic filters leave 4,706,123 primes including the first match. Its labels are (7925820610,57021211368,46485651245,69571086440); g=14725454361 gives row (6,28,123,265). Replay below (Node.js; the modular product splits into base-8192 limbs, with every intermediate integer strictly below 2^53 for the stated range).

```js
const rows=[[3,249,148,104],[3,249,266,340],[6,28,123,265],[6,146,123,29]];
const limit=300268004, maxP=354*limit+1, seg=1000000;
const mod=(x,m)=>(x%m+m)%m;
function bez(a,b) {
  if (!b) return [a,1,0];
  const [g,x,y]=bez(b,a%b);
  return [g,y,x-Math.floor(a/b)*y];
}
const coeff=rows.map(r=>{
  let g=354,v=[];
  for(const a of r){const [q,x,y]=bez(g,a);v=v.map(z=>z*x);v.push(y);g=q;}
  if(g!==1) throw Error("bad row");
  return v.map(z=>mod(z,354));
});
const cyc=Array(140).fill(0);
for(let k=0;k<140;k++){
  const p=354*k+1,a=p%5,b=p%7;
  if(!a||!b)continue;
  const l5=a===1||a===4,l7=([1,2,4].includes(b))===(p%4===1);
  if(k%4===1&&l5&&l7)cyc[k]=1;
  if(k%4===0&&!l5&&!l7)cyc[k]=2;
}
const small=new Uint8Array(Math.floor(Math.sqrt(maxP))+1),primes=[];
for(let p=2;p<small.length;p++)if(!small[p]){
  if(354%p)primes.push([p,mod(-bez(354,p)[1],p)]);
  for(let j=p*p;j<small.length;j+=p)small[j]=1;
}
let tested=0,hit;
outer:for(let lo=1;lo<=limit;lo+=seg){
  const hi=Math.min(lo+seg,limit+1),bad=new Uint8Array(hi-lo);
  for(const [p,z] of primes){
    if(p*p>354*hi+1)break;
    let k=z+Math.ceil((lo-z)/p)*p;
    if(354*k+1===p)k+=p;
    for(;k<hi;k+=p)bad[k-lo]=1;
  }
  for(let j=0,t=lo%140;j<hi-lo;j++,t=t===139?0:t+1){
    const f=cyc[t];if(!f||bad[j])continue;
    const k=lo+j,P=354*k+1;
    const mul=(a,b)=>{
      const B=8192,l=b%B,h=(b-l)/B,r=h%B;
      return (((((Math.floor(h/B)*a%P)*B+r*a)%P)*B)%P+l*a)%P;
    };
    const pow=(a,e)=>{
      let y=1;
      while(e){if(e%2)y=mul(y,a);e=Math.floor(e/2);if(e)a=mul(a,a);}
      return y;
    };
    tested++;
    const a=pow(2,k);
    if(pow(a,f===1?118:59)!==1)continue;
    const b=pow(3,k);
    if(f===1?b!==pow(a,83):pow(b,118)===1)continue;
    const L=[a,b,pow(5,k),pow(7,k)];
    for(let i=2*(f-1);i<2*f;i++){
      let g=1;
      for(let j=0;j<4;j++)if(coeff[i][j])g=mul(g,pow(L[j],coeff[i][j]));
      if([177,118,6].some(e=>pow(g,e)===1))continue;
      if(!rows[i].every((w,j)=>pow(g,w)===L[j]))continue;
      hit={P,k,g,L,row:rows[i],tested};break outer;
    }
  }
}
const expected={P:106294873417,k:300268004,g:14725454361,
  L:[7925820610,57021211368,46485651245,69571086440],row:[6,28,123,265],tested:4706123};
if(JSON.stringify(hit)!==JSON.stringify(expected))throw Error(JSON.stringify(hit));
console.log(hit);
```
