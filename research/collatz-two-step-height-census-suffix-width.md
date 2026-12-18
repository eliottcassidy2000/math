# Pair two halving steps before charging the cycle height

On the [447 periods in Banthia's list](https://github.com/anotb/collatz-density/blob/main/cycles/lengths.csv), with the source's stated trajectory inputs, every positive cycle would need **44,996,693,796,553 distinct odd sites at or above twice its minimum**. The least permitted fraction across the rows is about **0.9845%**. This extends the [one-step height cutoff](https://github.com/eliottcassidy2000/math/blob/bd3b06bb66208cf6af286370466c8a84ca315a65/research/littlewood-collatz-suffix-and-image-height-combined-447.md) and does not eliminate a period by itself.

Write k for odd sites, h for halvings, m for cycle minimum, s for sites at or above 2m, and R=2k−h. Take the cyclic word of accelerated halving exponents. Let A count letters 1, E be the sum of a−2 over all letters a≥3, and B count adjacent ordered words 12 (including the seam). Exactly A−E=R. Each 11 word ends at a site above 9m/4, so at most s such words occur. There are at most E words 1a with a≥3, since the latter letter then uses one unit of E. Splitting the occurrences of 1 by their next letter gives **B≥R−s**.

The A single-step images are distinct sites at least 3m/2. The B two-step images are distinct sites at least 9m/8, and disjoint from the first group: the incoming exponents are 2 and 1 respectively. Thus the nested height counts at (9m/8,3m/2,2m) are at least (2R−s,R,s). One may charge these counts without pretending they are disjoint: using the successive changes in 1/x gives

    m Σ_x 1/x ≤ k − (2R−s)/9 − 2R/9 − s/6
               = k − 4R/9 − s/18.

The cycle product therefore gives m < (18k−8R−s)/(54δ) where δ=h log 2−k log 3>0. This combines with the [suffix-width lower bound](https://github.com/eliottcassidy2000/math/blob/2814a04ea75c7fc3c0896504b01c092ac2167596/research/collatz-dyadic-gap-chain-discrete-halving-budget.md). Put g=k−s−1, C=3s+1, g=Cq+r. Then m exceeds (C−r)F(q)+rF(q+1), with F(0)=0 and F(t+1)=3F(t)+2^bitlength(3^t). The ratio of this width to 18k−8R−s decreases with s: removing a gap from a largest chain costs at least the current mean per gap by convexity, and adding slots decreases width further. The growth scale of the denominator is larger than g. The first feasible s in the minimum row is 44996693796553. The exact minimum relative quota is 731762964695544/74330983802537273.

The structural move is to retain terminal identity and the last two operations simultaneously. This is why the two sets of endpoints can be added at the lower height threshold. In the [marked gap-vector model](https://github.com/eliottcassidy2000/math/blob/89bb1b598e59e5371f20614fb6ab222f2e5ee012/research/collatz-marked-gap-chain-exact-primitive-width.md) the same principle controls which coordinates can share a lift; here it prevents double-counting the cyclic census.

## Exact replay

Read the source CSV as csv, use BigInt:
```js
const S=10n**75n;
function logs(q){
  let z=0n;
  for(let j=0n;j<160n;j++) z+=2n*S/((2n*j+1n)*q**(2n*j+1n));
  return [z,z+161n+4n*S/q**321n];
}
const [l2]=logs(3n),[,u3]=logs(2n);
const F=[0n]; let p=1n;
for(let i=0;i<161;i++,p*=3n) F.push(3n*F[i]+(1n<<BigInt(p.toString(2).length)));
let best=null,ratio=null,rows=0;
for(const line of csv.trim().split(/\r?\n/).slice(1)){
 const [n,k,h]=line.split(',').map(BigInt), D=54n*(h*l2-k*u3),R=2n*k-h;
 if(D<=0n||D*F[160]<18n*k*S) throw Error('precision');
 let lo=0n,hi=k-1n;
 while(lo<hi){
  let s=(lo+hi)/2n,G=k-s-1n,C=3n*s+1n,q=G/C,r=G%C;
  let ok=q<160n&&D*((C-r)*F[Number(q)]+r*F[Number(q+1n)])<(18n*k-8n*R-s)*S;
  if(ok)hi=s;else lo=s+1n;
 }
 rows++;
 if(!best||lo<best[1])best=[n,lo];
 if(!ratio||lo*ratio[2]<ratio[1]*k)ratio=[n,lo,k];
}
if(rows!==447||best[1]!==44996693796553n||ratio[1]!==731762964695544n) throw Error('replay');
```
