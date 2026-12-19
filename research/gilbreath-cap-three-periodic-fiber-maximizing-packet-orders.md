# Classifying the packets attaining the odd-probe fiber maxima

**Exact synthetic model result.** The [periodic prefactors](https://github.com/eliottcassidy2000/math/blob/91ca8ed9af85e0741c05ad8b442e4ff87971647f/research/gilbreath-one-parity-cap-three-exact-periodic-prefactors.md) give the maximum fiber size, but not how many different ordered packet patterns attain it. Use their convention m=n−1. A complete packet of cost c has weight c−1; a terminal run of cost t has weight t+1 (unrestricted F), or max(1,t) (best histogram slice G). The counts below count ordered packet-length patterns for this recurrence, **not** raw tapes, fixed-histogram labels, or stopping functions with extra external marks.

For m≥16 every optimum uses only complete costs 4 and 5. Let j be the number of cost-4 packets and k=(m−4j−t)/5 the number of cost-5 packets. The complete list is:

| Recurrence | terminal cost t | possible j |
|---|---:|---|
| F | 2 | 0,1,2,3 |
| F | 3 | 0,1,2,3,4 |
| G | 3 | 0,1,2,3 |
| G | 4 | 0,1,2,3,4 |

Retain only rows with k a nonnegative integer. All orderings of the j and k complete packets win. Thus the multiplicity is the sum of binom(j+k,j) over surviving templates; the histogram case is the unrestricted template shifted by one terminal site. For n=17,…,21 the unrestricted maxima 144,192,256,324,432 have **6,4,1,5,10** winning patterns. In particular 144 has two template types at n=17: (t,j,k)=(2,1,2) or (3,2,1), with three orders each. At n≡4 mod 5 the sole unrestricted type has j=0 and t=3, so the ordered pattern is unique.

## Finite core proof

The strict improvements in the [prefactor proof](https://github.com/eliottcassidy2000/math/blob/91ca8ed9af85e0741c05ad8b442e4ff87971647f/research/gilbreath-one-parity-cap-three-exact-periodic-prefactors.md) bound a terminal to 6, all complete costs to 8, and each multiplicity of a non-5 cost to 4. Remove every cost-5 packet. The core cost s is then at most 126. For residue s mod 5 compare each normalized core by adding cost-5 packets to reach the common reference cost 135+(s mod 5). Because the established maximum quadruples at every m≥16, this compares its product with the true maximum at every m≥16 where it fits, in both directions. The replay enumerates the 109375 cores for each recurrence and exactly identifies the nine winning cores reported above. Onset and raw path counts are separate from this core classification.

```js
const M=139, F=[1n], G=[1n];
for(let m=1;m<=M;m++){
 F[m]=BigInt(m+1);G[m]=BigInt(m);
 for(let c=2;c<=m;c++){
  const a=BigInt(c-1)*F[m-c],b=BigInt(c-1)*G[m-c];
  if(a>F[m])F[m]=a;if(b>G[m])G[m]=b;
 }
}
const costs=[2,3,4,6,7,8];
const choose=(n,k)=>{let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v;};
for(const [D,g] of [[F,0],[G,1]]){
 let num=0, wins=[];
 function go(q,s,v,A){
  if(q===costs.length){
   for(let t=0;t<=6;t++){
    num++;
    const w=s+t,L=135+w%5,f=4n**BigInt((L-w)/5);
    const p=v*BigInt(g?Math.max(1,t):t+1)*f;
    if(p>D[L])throw Error("maximum");
    if(p===D[L])wins.push([t,...A]);
   }
   return;
  }
  const c=costs[q];
  for(let j=0;j<=4;j++)go(q+1,s+j*c,v*BigInt(c-1)**BigInt(j),A.concat(j));
 }
 go(0,0,1n,[]);
 const wanted=[];
 for(const [t,J] of [[2+g,3],[3+g,4]])for(let j=0;j<=J;j++)
  wanted.push([t,0,0,j,0,0,0]);
 const serial=a=>a.map(x=>x.join()).sort().join("|");
 if(num!==109375||serial(wins)!==serial(wanted))throw Error("cores");
 if(!g) {
  const counts=[];
  for(let m=16;m<=20;m++)counts.push(wins.reduce((z,[t,_,__,j])=>{
   const k=(m-t-4*j)/5;
   return z+(k>=0&&Number.isInteger(k)?choose(j+k,j):0n);
  },0n));
  if(String(counts)!=="6,4,1,5,10")throw Error("orders");
 }
}
```

A shared numerical value is not a shared mechanism: the archived six-vertex tournament count 144 maximizes components under score-preserving arc flips, not ambiguity under a parity-restricted fold. No prime forcing is inferred from the synthetic packets.
