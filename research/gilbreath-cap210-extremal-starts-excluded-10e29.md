# Cap-210 extremal tape exclusion through 10^29

[Euler's 10^28 exclusion](https://github.com/eliottcassidy2000/math/blob/82289954b9ffc0365d2a831dcbaccb567d3a6b99/research/gilbreath-cap210-extremal-starts-excluded-10e28.md) and the [reflection lift-register replay](https://github.com/eliottcassidy2000/math/blob/d06400e3848df20d82abd5475d2fcc024c3fa80c/research/gilbreath-cap210-extremal-starts-excluded-10e27.md) extend another decimal order. Neither locally admissible 80-gap word has every endpoint prime if the starting prime is at most **10^29**. The upper bound through that height remains 79 gaps, or 73 saturated depth-six windows. No claim about arbitrary height or the full conjecture.

The base CRT remains 5,598,720 residues modulo 7858321551080267055879090. The new lift register has 12,726 bits. Construct each longer row by repeating an exact p-bit period, rather than filling each bit separately. Both tapes use the same base residues by reflection. The largest prime needed to empty any forward register is **317**, and for reverse **313**. This excludes all 12,726 shifts of every base residue (slightly more than the bounded interval itself). For starts below the wheel primes, the earlier height exclusion already applies.

To reproduce, take the linked reflection replay with X=10^29 and sieve limit 317, remove the assertion size===128, use the two side endpoints 317 and 313, and replace its individual lift-table calculation by the following p-periodic construction:
```js
const size=Number(X/M)+1, B=(1n<<BigInt(size))-1n;
if(size!==12726||S.length!==5598720)throw Error('register');
const rows=banks.map((W,side)=>P.filter(p=>p>67&&p<=(side?313:317)).map(p=>{
 const P=BigInt(p),m=Number(M%P);
 return [P,Array.from({length:p},(_,r)=>{
  let period=0n;
  for(let k=0;k<p;k++)if(W.get(p)[(r+k*m)%p])period|=1n<<BigInt(k);
  let T=0n;
  for(let j=0;j<size;j+=p)T|=period<<BigInt(j);
  return T&B;
 })];
}));
const last=[0,0];
for(const z of S)for(let side=0;side<2;side++){
 const r=side?(2n*M-z-15024n)%M:z;
 let v=B;
 for(const [p,T] of rows[side]){
  v&=T[Number(r%p)];
  if(!v){last[side]=Math.max(last[side],Number(p));break;}
 }
 if(v)throw Error('marked start survives');
}
if(String(last)!=='317,313')throw Error(last);
```
The exact repetition uses (r+(k+p)M) mod p=(r+kM) mod p. It does not assume a density estimate, and it preserves the separate marked starts of the two reversed tapes.
