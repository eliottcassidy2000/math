# The shortest hidden parity in consecutive high-band Gilbreath scans

The [eight-sign high-band tests](https://github.com/eliottcassidy2000/math/blob/928c91686923b0db35ada23b0cd90ccd692f4ebb/research/littlewood-gilbreath-eight-sign-multiband-cubic-log-charge.md) spend eight raw gap signs to detect a nonzero Pascal band named by three high bits. The [joint-rank formula](https://github.com/eliottcassidy2000/abstract-structures/blob/da1983d35cffedb05254ac1fa5f1fe334199b092/research/gilbreath-eight-sign-cube-run-exact-rank.md) counts the independent constraints across any run. Here we determine their **minimum nonzero physical weight** and the largest sub-bank still indistinguishable on all shorter marginals. The distinction matters: rank is not minimum read size.

## Exact shortest constraint

Take a dyadic width P, a nonempty set of positive high addresses A, and H consecutive endpoints with every low address tested. Set
```
l = 1+ceil((H−1)/P),  S = A + {0,…,l−1}.
d = 2^min_{s in S} popcount(s).
```
Then d is exactly the least number of physical raw entries in a nonzero XOR of the prescribed tests. A uniform fair bit tape conditioned on all the tests being even therefore still has fair marginals on every d−1 distinct raw sites, but not on every d-site set. This is a fair conditional law, not a statement about actual prime probabilities.

Indeed, after grouping raw sites by their residue modulo P, a lane with l′ occupied base positions has test polynomials zʲ(1+z)ᵃ, with 0≤j<l′ and a∈A. The lane has either l or l−1 positions (and at least one has l). In t=1+z the span is precisely that of tˢ for s∈A+[0,l′−1], by the unitriangular transformation on the consecutive j. Different lanes have disjoint raw supports. Within each lane the [Massey–Costello–Justesen weight-retaining property](https://backend.orbit.dtu.dk/ws/files/4637283/J%C3%B8rn.pdf) says a combination cannot have fewer nonzero physical coefficients than the least-degree t-power appearing in it. The bound is attained by the t-power of least binary popcount in the allowed set.

For completeness, the binary form follows by a degree induction. Write f(z)=U(z)+z^Q V(z)=U+V+t^Q V, with Q a power of two and deg U,deg V<Q. If U+V≠0 the lowest t-degree is the one in U+V; the physical Hamming weight wt(U)+wt(V)≥wt(U+V). If U=V the lowest degree is Q plus that of V and the physical weight is 2wt(V). In both cases induction gives wt(f)≥2^popcount(lowest t-degree). The monomial tˢ meets equality by Lucas. The marginal statement is linear duality: a coordinate projection of the uniform kernel is uniform on its image, and this image is proper iff some nonzero test-span word is supported on those coordinates.

For the full bank of all weight-k addresses (2≤k≤q), one endpoint has d=2^k, but two endpoints already give d=2, including at huge P. One long lane holds the forms t^(2^k−1) and z·t^(2^k−1); their sum is t^(2^k)=1+z^(2^k). So for k=3 the exact jump is from seven-wise fair to failure of pairwise fairness. This is for the **high-band** bank, distinct from the [low-face sliding-cube jump from 15 to 2](https://github.com/eliottcassidy2000/math/blob/5882d62ca3063b38dfe6835737e2e188a4e0887f/research/ramanujan-gilbreath-sliding-cube-rank-and-sharp-lag-independence.md).

## The largest bank that keeps every short marginal fair

When every address must have exactly k set bits, retaining distance 2^k is equivalent to keeping only addresses a for which every integer in [a,a+l) has popcount at least k. This gives the **unique inclusion-maximal** bank under the requirement; removing other addresses cannot repair a single offending t-exponent.

For any a of weight k≥2, the first smaller-popcount address above it is obtained by setting the lowest zero bit i strictly above the second lowest one-bit, then setting all lower bits to zero. To prove this, the highest changed bit of a larger number must be a zero i of a going to one. Clearing every lower bit is the smallest integer with that highest change, and it lowers popcount exactly if those lower bits originally contained at least two ones. Taking the lowest possible i minimizes the resulting integer. The exact survival test for any run H is therefore
```
l ≤ 2^i−(a mod 2^i).
```

When l=2^b, 0≤b<q, the size of the maximal bank is
```
binom(q−b,k) + b binom(q−b−1,k−1).
```
Write a=u·2^b+v. If v=0 the whole window stays in the same high block and cannot reduce popcount. If v≠0 the interval visits the first address of the next high block; its popcount is wt(u+1)≤wt(u)+1. This rules out wt(v)≥2. If wt(v)=1, the first high block contains only positive low parts, so it is safe there, and the next block is safe iff u is even. Hence choose k bits above the seam, or choose one of b low bits and k−1 above the seam with bit b excluded. The largest H with l=2^b is 1+P(2^b−1). At q=8,k=3,P=256 this keeps **40 of 56 bands** with seven-wise fair raw marginals conditioned on all-even scans across **769 consecutive endpoints**. The bank still contains Θ(q^k) disjoint bands for fixed b; it does not provide the prime sign supply.

### Archive transfers

- [Zeckendorf tiling carry states](https://github.com/eliottcassidy2000/math/blob/9b01bc928bb951c860c36c16c551c8af6104422a/05-knowledge/results/gauss_zeckendorf89_tournament_two_tilings_gilbreath_finite_carry_20261212.md): keep the named states on either side of the cut. Here the next high block is an explicit binary carry, not a Fibonacci-normalization transition.
- [July runner pair-overlap law](https://github.com/eliottcassidy2000/math/blob/d1bb179b0e81ff74026695ee84573ad1973f2d9b/01-canon/theorems/LEM-042-pair-overlap-law.md): the full-period count does not determine a positioned window. That distinction motivates retaining the actual shift interval rather than replacing it with just its length in the support test.
- [Golay octad reads](https://github.com/eliottcassidy2000/math/blob/e78224490f2ecfde83f41c2b91208c67ee84fb8e/research/heraclitus_golay_octad_report_fault_thresholds_20261215.md): the smallest dual support marks the first marginal that distinguishes a class. Here that support can collapse after sliding; no Golay code identification is claimed.
- The [disjoint-owner atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-disjoint-triangles-odd-phase-colors.md) suggests counting only disjoint depth bands and preserving their entry/exit marks. Seven-wise fair marginals do not supply an odd driver in any specific band.

### Replay

Exhausts 37 small row-space weight problems and checks all 330 dyadic bank counts for 2≤q≤10, including the first-lower-popcount rule.

```js

const pop=x=>{let k=0;while(x){x&=x-1;k++;}return k;};
const C=(q,k)=>k<0||k>q?0:k===0?1:C(q-1,k-1)+C(q-1,k);
function first(a){
 if(pop(a)<2)return Infinity;
 let i=0;for(let t=0;t<2;i++)if(a>>i&1)t++;
 while(a>>i&1)i++;
 return (1<<i)-(a&((1<<i)-1));
}
function polys(a){let z=0n;for(let j=a;;j=(j-1)&a){z^=1n<<BigInt(j);if(!j)break;}return z;}
const bit=x=>x.toString(2).replaceAll("0","").length;
let exact=0,count=0;
for(let q=2;q<=10;q++)for(let k=2;k<=q;k++){
 const A=Array.from({length:1<<q},(_,i)=>i).filter(x=>pop(x)===k);
 for(let b=0;b<q;b++){
  let n=0;for(const a of A){
   let v=1;while(pop(a+v)>=k)v++;
   if(v!==first(a))throw Error([a,v,first(a)]);
   if(v>=2**b)n++;
  }
  if(n!==C(q-b,k)+b*C(q-b-1,k-1))throw Error([q,k,b,n]);count++;
 }
 if(q>4)continue;
 for(let l=1;l<=4;l++)for(const chosen of [A,A.filter(a=>first(a)>=l)]){
   if(!chosen.length)continue;
   const E=[...new Set(chosen.flatMap(a=>Array.from({length:l},(_,i)=>i+a)))];
   if(E.length>16)continue;
   const F=E.map(polys);
   let w=100,last=0,u=0n;
   for(let i=1;i<2**E.length;i++){
    const g=i^(i>>1),d=g^last;u^=F[31-Math.clz32(d)];last=g;w=Math.min(w,bit(u));
   }
   if(w!==2**Math.min(...E.map(pop)))throw Error([q,k,l,w]);exact++;
 }
}
if(exact!==37||count!==330)throw Error([exact,count]);
```

## Finite consecutive-prime audit through 10,000,000

On the actual half-gaps from prime 3, I checked every endpoint for which all 56 bands fit in the prefix. A band is active exactly when the associated rolling word has an odd bit (the low Pascal transform is invertible). The narrower bank is the optimal 40-address family above, using l=4 and keeping the same eligibility for a direct comparison. The table reports minima over endpoints, not averages. The last prime is 9,999,991.

| Width P | Eligible prime endpoints | Minimum active of 56 | Minimum active of 40 |
|--:|--:|--:|--:|
| 4 | 663,678 | 41 | 28 |
| 8 | 662,778 | 51 | 36 |
| 16 | 660,978 | 54 | 39 |
| 32 | 657,378 | 56 | 40 |
| 64 | 650,178 | 56 | 40 |
| 256 | 606,978 | 56 | 40 |

At width 16 the retained bank can lose one band (first at 68,639); at width 32 and all larger tested widths no retained or discarded band is ever empty in this range. In particular all 40 retained bands are active at every one of 606,978 eligible endpoints at width 256. This verifies the finite sign supply on the same bank whose all-even conditioning can hide from seven-site marginals for 769 scans. It supplies no uniform arithmetic lower bound at growing P and does not control the height folds.

```js

const X=10000000, B=new Uint8Array((X>>4)+1),a=[],pr=[];let last=3;
const mark=n=>B[n>>4] & (1<<((n>>1)&7));
for(let p=3;p*p<=X;p+=2)if(!mark(p))for(let j=p*p;j<=X;j+=2*p)B[j>>4]|=1<<((j>>1)&7);
for(let p=5;p<=X;p+=2)if(!mark(p)){a.push(((p-last)>>1)&1);pr.push(p);last=p;}
const pc=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
const run=(P,q,k)=>{
 const A=Array.from({length:1<<q},(_,i)=>i).filter(x=>pc(x)===k),mask=A.at(-1);
 const start=(mask+1)*P-1, N=a.length, active=new Uint8Array(N), kept=new Uint8Array(N), h=new Uint8Array(N);
 for(const v of A){
  const l=v&3, safe=l===0||(pc(l)===1&&!(v&4));
  const sub=[];for(let j=v;;j=(j-1)&v){sub.push(j*P);if(!j)break;}
  h.fill(0);let n=0;
  for(let e=v*P;e<N;e++){let b=0;for(const j of sub)b^=a[e-j];h[e]=b;n+=b-h[e-P];
    if(e>=start&&n>0){active[e]++;if(safe)kept[e]++;}
  }
 }
 const min=[A.length,40],at=[null,null];
 for(let e=start;e<N;e++){if(active[e]<min[0]){min[0]=active[e];at[0]=pr[e];}
  if(kept[e]<min[1]){min[1]=kept[e];at[1]=pr[e];}}
 return {P,end:pr.at(-1),N:N-start,min,at};
};
const actual=[4,8,16,32,64,256].map(P=>run(P,8,3));
const expected=[{"P":4,"end":9999991,"N":663678,"min":[41,28],"at":[8890243,9854717]},{"P":8,"end":9999991,"N":662778,"min":[51,36],"at":[2008781,446009]},{"P":16,"end":9999991,"N":660978,"min":[54,39],"at":[3989683,68639]},{"P":32,"end":9999991,"N":657378,"min":[56,40],"at":[null,null]},{"P":64,"end":9999991,"N":650178,"min":[56,40],"at":[null,null]},{"P":256,"end":9999991,"N":606978,"min":[56,40],"at":[null,null]}];
if(JSON.stringify(actual)!==JSON.stringify(expected))throw Error(JSON.stringify(actual));

```
