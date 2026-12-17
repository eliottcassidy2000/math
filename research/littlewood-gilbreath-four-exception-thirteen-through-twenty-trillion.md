# The four-exception prime-run maximum stays twelve through 20 trillion

In the 6/12-gap sector allowing at most four gaps of size 12, there is still no 13-prime consecutive run starting at or below 2·10^13. The exact maximum there is therefore **12**, by the [verified twelve-prime witness](https://github.com/eliottcassidy2000/math/blob/2f00e0ebf9e96bdf427e16cc7711d2f34a981e7e/research/fermat-gilbreath-actual-twelve-four-exception-five-trillion.md). The all-height bracket is unchanged at **12–14**. This extends the [ten-trillion cutoff](https://github.com/eliottcassidy2000/math/blob/b5398ec63e88cd44aa00d6a70f9f9fe261cf75e8/research/fermat-gilbreath-blind-cubic-apex-12-13-14-and-ten-trillion-sieve.md). It is a finite result in one prime-run sector, not a claim about the Gilbreath wall.

All four possible thirteen-site prefixes were searched at starts 10^13 < P ≤ 2·10^13; none even had all thirteen marked sites prime. Thus no test of intervening sites was needed for this increment. In the template order below, the exact numbers of starts passing 23# are 64,547,110; 86,062,808; 86,062,816; and 64,547,112. These are wheel candidates, not prime lists.

## Replay

Use the `ps`, `pow`, and `prime` definitions from the [trillion-height replay](https://github.com/eliottcassidy2000/math/blob/f53258aec04ce8c1250952873d6549d48bbe9863/research/fermat-gilbreath-four-exception-eleven-actual-trillion-sharp.md). In each 23# block, cache the subset of wheel offsets passing 29 and 31 by the two residues of the block's base. Testing 37 then just adds the precomputed residue of the offset. Apply the other screening primes through 257 and the deterministic strong-pseudoprime test to all marked sites. The top tested site is less than 2.1·10^13, inside the stated seven-base bound. This cache changes the enumeration cost, never the set of candidates.

```js
function fast(L,lo,hi) {
 let m=1,R=[0];for(const p of ps.slice(0,9)){const v=Array.from({length:p},(_,r)=>L.every(o=>(r+o)%p)),W=[];for(const r of R)for(let i=0;i<p;i++){const n=r+i*m;if(v[n%p])W.push(n);}R=W;m*=p;}
 const F=ps.filter(p=>p>=29&&p<=257).map(p=>[p,Uint8Array.from({length:p},(_,r)=>+L.every(o=>(r+o)%p))]);
 const V=Array.from({length:899},(_,j)=>Int32Array.from(R.filter(r=>F[0][1][(r+j%29)%29]&&F[1][1][(r+Math.floor(j/29))%31])));
 const I=Array.from({length:47},(_,i)=>2*i+2).filter(x=>!L.includes(x)),hits=[];
 const K=F[2][1];const K2=Uint8Array.from({length:74},(_,i)=>K[i%37]);
 // use a compressed per-selection pair: wheel offset and residue mod37
 const VF=V.map(a=>{const x=new Int32Array(a.length*2);for(let i=0;i<a.length;i++){x[2*i]=a[i];x[2*i+1]=a[i]%37;}return x;});
 for(let z=Math.floor(lo/m)*m;z<=hi;z+=m){
  const A=VF[z%29+29*(z%31)],k=z%37;
  for(let i=0;i<A.length;i+=2){
   if(!K2[k+A[i+1]])continue;
   const n=z+A[i];if(n<lo||n>hi)continue;
   let j=3;for(;j<F.length;j++)if(!F[j][1][n%F[j][0]])break;
   if(j===F.length&&L.every(o=>prime(n+o)))hits.push([n,I.filter(o=>prime(n+o))]);
  }
 }
 return hits;
}

const L=[[0,6,18,24,36,48,54,60,66,78,84,90,96],
         [0,6,12,24,30,42,54,60,66,72,84,90,96],
         [0,6,12,24,30,36,42,54,66,72,84,90,96],
         [0,6,12,18,30,36,42,48,60,72,78,90,96]];
const got=L.map(x=>fast(x,10**13+1,2*10**13));
if(JSON.stringify(got)!=='[[],[],[],[]]')throw Error(JSON.stringify(got));
```
