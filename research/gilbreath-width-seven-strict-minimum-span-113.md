# Exact width-seven strict collision: minimum span 113

For seven gaps, pin the first and last gaps and total span, and save all comparison signs. Three exact offset moments cannot recover the apex. Building on the [width-six census](https://github.com/eliottcassidy2000/math/blob/e1956704f637a89c930e83fc6eb512dca7461033/research/heraclitus-gilbreath-moment-hierarchy-width-five-six.md), the [strict existence construction](https://github.com/eliottcassidy2000/math/blob/a458fae534b3b2b32998e796f7b9ef69b1b34f49/research/riemann-gilbreath-width-seven-unit-apex-three-moment-collision.md) and the [span 63 with ties](https://github.com/eliottcassidy2000/math/blob/78f22f3875ac0b13fc267f57108dfebcfbb97962/research/hardy-gilbreath-width-seven-sharp-span-and-mod-four.md), the **exact least strict span is 113**, with two unordered pairs up to simultaneous reflection:
```
0 12 26 34 57 60 99 113    vs    0 12 25 36 54 62 99 113
0 12 27 35 58 61 99 113    vs    0 12 26 37 55 63 99 113
```
Both pairs give apices 5 and 1 and the sign tape `+-+-+- / ++++- / +-+- / -+- / +- / -`. The free-entry moment triples are (177,8681,458073) and (181,9039,484651), respectively, one common triple per pair. Both pairs have odd free-entry sum; restricting the search to integer means or half-integer Hadamard coordinates in the wrong normalization can miss the minimum.

## Complete reduction to a three-dimensional search

For the four free entries t, let s be their sum and take the sorted centered tuple r=4t−s. Its four entries are congruent mod 4. A zero-sum sorted quadruple can be written
```
(-i-j-k, i+j-k, i-j+k, -i+j+k),  i<j<k,
```
where (i,j,k) are the half-sums of pairs of the last three centered entries. The quadratic and cubic moments are 4(i²+j²+k²) and −24ijk. Pairwise sign flips and permutation of the three Hadamard coordinates leave the unordered quartet unchanged. If their product vanishes the quartet is symmetric, its three internal gaps have equal outer gaps, and there must be a tie. For a nonzero product choose the same global reflection for both boards to get i,j,k positive, and then sort the parameters. They are integers of common parity, not necessarily even.

Within a pair the invariants are the norm, product, and the common mod-4 class. The internal three-gap tape is a necessary subtriangle test. Subtract the smaller leftmost centered entry across the pair and divide by 4: both normalized quartets are integral and have the same mean, so translating them together preserves the first three power sums. For a span H, j+k≤2(H−4) for each board, from the four shared exterior gaps and the identity max(t)−min(t)=(j+k)/2. The remaining choices are the shared translation, first offset, penultimate offset, and endpoint; the replay checks them exactly.

## Compact exhaustive replay

```js
const H=113,N=2*(H-4),B=new Map(),shapes=[];
function sig(a){
 let u=a.slice(1).map((x,i)=>x-a[i]),r=0;
 while(u.length>1){
  const v=[];
  for(let i=1;i<u.length;i++){
   const d=u[i]-u[i-1]; if(!d)return [-1,0];
   r=3*r+1+Math.sign(d);v.push(Math.abs(d));
  }
  u=v;
 }
 return [r,u[0]];
}
for(let i=1;i<N/2;i++)for(let j=i+2;j<N/2;j+=2)for(let k=j+2;k<=N-j;k+=2){
 const a=[-i-j-k,i+j-k,i-j+k,-i+j+k],g=sig(a);
 if(g[0]<0)continue;
 const key=[i*i+j*j+k*k,i*j*k,a[0]&3,g[0]].join(),r=B.get(key);
 if(!r){B.set(key,[a]);continue;}
 for(const c of r){
  const h=Math.min(a[0],c[0]),u=a.map(x=>(x-h)/4),v=c.map(x=>(x-h)/4);
  const m=Math.max(u[3],v[3]);if(m+4<=H)shapes.push({u,v,m});
 }
 r.push(a);
}
const hits=[];
for(let S=7;S<=H;S++)for(const {u,v,m} of shapes)
 for(let e=2;e<=S-m-2;e++)for(let f=1;f<e;f++)for(let l=e+m+1;l<S;l++){
  const a=[0,f,...u.map(x=>x+e),l,S],b=[0,f,...v.map(x=>x+e),l,S];
  const g=sig(a),h=sig(b);
  if(g[0]>=0&&g[0]===h[0]&&g[1]!==h[1])hits.push([S,a,b,g[1],h[1]]);
 }
if(hits.length!==2||hits.some(x=>x[0]!==113||x[3]!==5||x[4]!==1))throw Error(JSON.stringify(hits));
```

## Unit apex with wheel guards at span 337

The unscaled minimum shapes are obstructed mod 3 and 5. For the first pair, multiply all offsets except the endpoint by M and use endpoint 112M+1. At normalized endpoint 112 only the smaller final comparison vanishes; along (112,113] the displayed strict tape is constant and the apices are 4+(S−112) and S−112. Thus for any positive integer M the apices are 4M+1 and 1. Already M=3 gives admissible doubled half-offsets at span 337 in half-gap units: modulo 3, 5 and 7 each of the two boards misses a residue, mod 2 is constant, and larger primes cannot be covered by eight points. For a joint arbitrarily large wheel take M divisible by the odd wheel and all odd primes ≤16, and separate the boards by a multiple of that wheel larger than their span. This is admissibility, not actual consecutive-prime realization.
