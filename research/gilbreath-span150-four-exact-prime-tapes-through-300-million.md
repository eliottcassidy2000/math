# Prime realization scan for the four minimum strict admissible tapes

The [span-150 theorem](https://github.com/eliottcassidy2000/math/blob/7a7882e7581d93cd3d2346a8269cd3af95e70183/research/gilbreath-width-seven-sharp-wheel-admissible-span-150.md) gives two boards and their reflections. Using actual offsets twice the half-offsets, an independent segmented sieve checks all odd starts ≤300,000,000, including every intervening odd site in the length-300 window. In the order below, the numbers of all-marked-prime starts are **14, 19, 20, 9**, and **none** is a consecutive window. Their first all-marked-prime starts are 585839, 928769, 582721, and 10794391. This extends the independent [20-million scan](https://github.com/eliottcassidy2000/abstract-structures/blob/d889667af3be206cc1b68f592f2857837cc33e77/abstract-concepts/gilbreath-ideal-moments-prime-wheel-rigidity-and-span150.md); it does not enumerate other width-seven shapes or exclude realization above the cutoff.

The sieve stores one location per odd integer; each block includes a right overlap of 150 such locations, so the last marker is always checked. Odd primes through the square root of the largest possible endpoint suffice. One is marked composite explicitly and start 2 is impossible because all the positive offsets here are even.

```js
console.log(((limit)=>{
const bases=[[0,1,25,36,124,142,145,150],[0,1,22,40,121,144,145,150]],os=[...bases,...bases.map(b=>[...b].reverse().map(x=>150-x))];
const max=Math.floor(Math.sqrt(limit+302)), ps=[];
for(let p=3;p<=max;p+=2){if(ps.every(q=>q*q>p||p%q))ps.push(p)}
const vals=os.map(()=>({hits:0,exact:0,first:null,firstExact:null}));
const block=2**21;
for(let L=0;2*L+1<=limit;L+=block){
 let end=Math.min(L+block, (limit+1)>>1), A=new Uint8Array(end-L+150);
 if(L===0)A[0]=1;
 for(const p of ps){
 const b=(p-1)>>1;let j=Math.max(Math.ceil((L-b)/p)*p+b,(p*p-1)>>1)-L;
 for(;j<A.length;j+=p)A[j]=1;
 }
 for(let k=0;k<os.length;k++){
 let o=os[k],v=vals[k], b=o[1], c=o[6], p0=o[2],p1=o[3],p2=o[4],p3=o[5];
 for(let i=0;i<end-L;i++)if(!(A[i]|A[i+b]|A[i+c]|A[i+150]|A[i+p0]|A[i+p1]|A[i+p2]|A[i+p3])){
  v.hits++;let start=2*(L+i)+1;if(v.first===null)v.first=start;
  let ok=true;
  for(let j=1,h=1;j<150;j++){if(j===o[h])h++;else if(!A[i+j]){ok=false;break}}
  if(ok){v.exact++;if(v.firstExact===null)v.firstExact=start;}
 }
 }
}
return vals;
})(300000000))
```
