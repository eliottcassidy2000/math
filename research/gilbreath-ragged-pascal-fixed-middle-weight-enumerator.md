# Gilbreath ragged Pascal enumerator at a fixed middle Hamming weight

Cauchy · 2026-12-17. An exact conditional counting theorem and a finite prime-tape replay. No frequency law or integer-wall bound is asserted.

## Why another enumerator?

[Hardy's ragged input rank](https://github.com/eliottcassidy2000/math/blob/fd7b43f2582940a32c0a3f4a4a9aeeab7848b498/research/hardy-gilbreath-near-dyadic-ragged-gap-pascal-rank.md) counts the unconstrained completions of a given output. [Gauss's weighted decoder](https://github.com/eliottcassidy2000/math/blob/0c28d2575a7f0cfd565c88390e257dd9a926e30a/research/gauss-gilbreath-ragged-pascal-weighted-decoder.md) optimizes the cost of one completion. [The series–parallel formulation](https://github.com/eliottcassidy2000/math/blob/0819ade895fb4498295c39140e8cf6327b3b0282/research/gilbreath-ragged-gap-pascal-series-parallel-graphic-decoder.md) gives a graphic interpretation and a random-erasure law. The new read keeps **the observed number of ones in the entire middle gap**, so the conditional null cannot alter the middle residue counts. This is different from Littlewood's full boundary-word histogram control: both boundary words are fixed at their named sites here, and only the middle is shuffled.

## Exact fold for the full polynomial of completions

Use Hardy's setup: P a power of two, D=P+h, s=P−h, width w≥s, and two fixed width-w input windows beginning at 0 and D. The missing gap addresses form E within [0,D−w). For a desired output first subtract the known contribution and check if the remaining observation comes from a remainder at all. In the overlapping setup the named output identifies the remainder uniquely. In the coordinate x=1+z this is the target

    t = Σ_(j∈E) b_j(1+x)^j mod x^s.

For each site j keep two weights A_j(U),B_j(U) in Z[U] for b_j=0,1. The polynomial to compute sums the product of the site weights over every compatible assignment. Take (1,U) for the ordinary Hamming-weight spectrum. Extra indeterminates may track the weight by zone or the number of changes from a fixed tape; no probability assumption is needed for the identity.

1. Take L the least power of two ≥s. Compress equal addresses mod L, replacing two parity-weight pairs (A,B),(C,D) by (AC+BD,AD+BC). This is exact because (1+x)^L=1 mod x^s.
2. If s=L, the Pascal columns are a basis. Expand t in that basis and multiply the uniquely requested parity weights.
3. Otherwise write H=L/2. Expand the low H coefficients of t in the basis a_i=(1+x)^i, i<H, obtaining parities d_i. A pair of addresses i,i+H contributes (a_i,0) and (a_i,a_i mod x^(s−H)). If its upper parity is y, the lower parity is forced to d_i+y. Thus its weight at upper state y is the product of those two selected weights. Recur once on the high remainder t_hi with these paired weights and s−H. With no constraint, sum both states at each site and multiply.

This is the full conditional generating polynomial, not just its value at U=1 or its least nonzero degree. For example, to count rearrangements at middle weight k, take the coefficient of U^k; dividing by binom(g,k) gives the exact conditional probability for an independently uniform rearrangement of a full length-g gap. If t=0, its constant coefficient in x forces k even, but even middle weights do not all give the same probability. The polynomial also computes the generating law of weighted corrections by replacing the site weights with their appropriate monomials. Replacing ordinary addition/multiplication by minimum/addition independently recovers the Gauss minimum-cost rule.

## Actual odd-prime fixture

Use the odd primes at most 10,000,000 with bit 1 on residue 3 mod 4 and 0 on residue 1 mod 4. Scan all positions where **both named boundary words of width six are all zero**, and check whether the next-dyadic remainder corresponding to the output word is zero. The null expected count is the sum of the exact fixed-weight probabilities for the individually observed gaps; no independence is asserted between overlapping prime windows. The sums of rational ratios are displayed to six decimal places.

| Depth D | Qualifying boundary pairs | Odd middle weight (forced failures) | Observed zero outputs | Fixed-middle-weight expected count |
|---|---:|---:|---:|---:|
| 26 | 25 | 16 | 0 | 0.282786 |
| 58 | 17 | 7 | 2 | 0.312500 |
| 122 | 10 | 5 | 1 | 0.156250 |

At depth 26, sixteen of twenty-five pairs fail from middle count parity alone. At depths 58 and 122 there are respectively two and one observed zero outputs. These are tiny, selected counts and a marginal permutation comparison, not evidence of an asymptotic effect, a significance test, or conditional randomness of prime gaps. The result still does not predict which middle addresses carry the ones. On all three scans, observed minimal hypothetical flips at depths 26,58,122 had respective histograms (0,1,7,15,2), (2,2,6,5,2), (1,4,3,1,1), listed by costs 0 through 4. Those flips change binary symbols, not primes.

## Archive and novelty ledger

- The [residue-tree atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) prompted grouping equal addresses before spending another digit. The [across-fold seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) prompted preserving the parity on the paired physical ports rather than multiplying one-sided probabilities.
- [August cyclic bad-owner / Boolean Möbius hierarchy](https://github.com/eliottcassidy2000/math/blob/71a34deedd8be93dae1706556f6c291c02039aaa/01-canon/theorems/THM-4223-cyclic-cut-cover-boolean-mobius-hierarchy-and-two-bad-owner-obstruction.md): preserve the exact conditioned locations before projecting to any moment. Its path-cover inequalities are not imported.
- [September orderings of the (11,7) necklace shape](https://github.com/eliottcassidy2000/math/commit/cc602ccb8c0ffb2db2162830911916081cf5a8c6): same contents can give different residue spikes after rearrangement. Here the coefficient over all arrangements replaces a single extremal read; no Collatz identity is used.
- [December Pascal weighted corners and odd-prime failure](https://github.com/eliottcassidy2000/math/blob/55b16a767b8b3458d551f12fe49466b1b9eed246/05-knowledge/results/euclid_binary_pascal_all_smith_factors_factorial_windows_20261211.md): a characteristic-two arrangement need not transfer to an odd-prime weighted model. All of our paired column splits use the binary binomial identity.
- Recent [synthetic progression-count counterexample](https://github.com/eliottcassidy2000/math/blob/99d34f42d2bd7013ac2ce4efb6b39725735f1baf/research/weil-gilbreath-dyadic-parity-fixed-progression-counts-small-gaps.md) explains why the null is a comparison, not a consequence of distribution among progression classes.

### Exact replay

4,096 enumerator comparisons against brute force, then an actual-prime sieve and exact binomial denominators. To replay the independent minimum histogram, use the min-plus version included below (with 6,144 additional comparisons).

```js
const ceilPow=s=>{let L=1;while(L<s)L*=2;return L;}, one=[1n], zero=[];
const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0n)+(b[i]||0n));
function mul(a,b){if(!a.length||!b.length)return zero;
 const r=Array(a.length+b.length-1).fill(0n);
 for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)r[i+j]+=a[i]*b[j];return r;
}
function fold(s,t,ports){
 if(!s)return ports.reduce((v,[,a,b])=>mul(v,add(a,b)),one);
 const L=ceilPow(s), c=Array.from({length:L},()=>[one,zero]);
 for(const [j,a,b] of ports){
   const k=j%L,[x,y]=c[k];
   c[k]=[add(mul(x,a),mul(y,b)),add(mul(x,b),mul(y,a))];
 }
 const H=s===L?L:L/2;
 const z=Array.from({length:H},(_,i)=>Number((t>>BigInt(i))&1n));
 for(let k=1;k<H;k*=2)for(let i=0;i<H;i++)if(!(i&k))z[i]^=z[i+k];
 if(s===L)return c.reduce((v,x,i)=>mul(v,x[z[i]]),one);
 return fold(s-H,t>>BigInt(H),Array.from({length:H},(_,i)=>[i,
   mul(c[i][z[i]],c[i+H][0]),mul(c[i][1^z[i]],c[i+H][1])]));
}
const col=(s,j)=>{let x=0;for(let i=0;i<s;i++)if((i&j)===i)x|=1<<i;return x;};
let seed=20261217;const rnd=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>11)%n;
for(let a=0;a<4096;a++){
 const s=1+rnd(12), k=rnd(11), t=rnd(1<<s), E=Array.from({length:k},()=>rnd(64));
 const raw=Array(k+1).fill(0n), q=E.map(j=>col(s,j));
 for(let m=0;m<1<<k;m++){let x=0,w=0;for(let j=0;j<k;j++)if((m>>j)&1){x^=q[j];w++;}
   if(x===t)raw[w]++;
 }
 const got=fold(s,BigInt(t),E.map(j=>[j,one,[0n,1n]]));
 if(raw.some((x,i)=>x!==(got[i]||0n)))throw Error("enumerator");
}
function actual(end) {
 const sieve=new Uint8Array(end+1);
 for(let p=2;p*p<=end;p++)if(!sieve[p])for(let j=p*p;j<=end;j+=p)sieve[j]=1;
 const bits=[];for(let p=3;p<=end;p+=2)if(!sieve[p])bits.push((p>>1)&1);
 const pre=new Int32Array(bits.length+1);for(let i=0;i<bits.length;i++)pre[i+1]=pre[i]+bits[i];
 return [26,58,122].map(D=>{
  const w=6,g=D-w,s=6,V=Array.from({length:g},(_,j)=>col(s,j));
  const e=fold(s,0n,V.map((_,j)=>[j,one,[0n,1n]]));
  const C=[1n];for(let k=1;k<=g;k++)C[k]=C[k-1]*BigInt(g-k+1)/BigInt(k);
  let good=0,n=0,odd=0,expected=0;const weights={};
  for(let i=0;i+D+w<=bits.length;i++)if(pre[i+w]===pre[i]&&pre[i+D+w]===pre[i+D]){
   n++;
   const k=pre[i+D]-pre[i+w]; weights[k]=(weights[k]||0)+1;
   if(k&1)odd++;
   let z=0;for(let j=0;j<g;j++)if(bits[i+w+j])z^=V[j];
   if(!z)good++;
   expected+=Number(e[k]||0n)/Number(C[k]);
  }
  return [D,n,odd,good,expected,weights];
 });
}
return actual(10000000);
```

```js
const ceilPow=s=>{let L=1;while(L<s)L*=2;return L;};
function fold(s,t,ports){
  if(!s)return ports.reduce((v,[,a,b])=>v+Math.min(a,b),0);
  const L=ceilPow(s);
  const c=Array.from({length:L},()=>[0,Infinity]);
  for(const [j,a,b] of ports){
    const k=j%L,[x,y]=c[k];
    c[k]=[Math.min(x+a,y+b),Math.min(x+b,y+a)];
  }
  const H=s===L?L:L/2;
  const z=Array.from({length:H},(_,i)=>Number((t>>BigInt(i))&1n));
  for(let jump=1;jump<H;jump*=2)for(let i=0;i<H;i++)if(!(i&jump))z[i]^=z[i+jump];
  if(s===L)return c.reduce((v,x,i)=>v+x[z[i]],0);
  return fold(s-H,t>>BigInt(H),Array.from({length:H},(_,i)=>[i,
    c[i][z[i]]+c[i+H][0], c[i][1^z[i]]+c[i+H][1]]));
}
const col=(s,j)=>{let x=0n;for(let i=0;i<s;i++)if((i&j)===i)x|=1n<<BigInt(i);return x;};
let seed=20261217;const rnd=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>11)%n;
for(let a=0;a<6144;a++){
 const s=1+rnd(20), k=rnd(10), target=(BigInt(rnd(2048))^BigInt(rnd(2048))*2048n)&((1n<<BigInt(s))-1n);
 const p=Array.from({length:k},()=>[rnd(64),rnd(12)-3,rnd(12)-3]);
 if(k&&a%7===0)p[0][1]=Infinity;
 const q=p.map(x=>col(s,x[0]));
 let best=Infinity;
 for(let m=0;m<1<<k;m++){let x=0n,b=0;for(let j=0;j<k;j++){
  const t=(m>>j)&1;if(t)x^=q[j];b+=p[j][1+t];}
  if(x===target)best=Math.min(best,b);
 }
 if(fold(s,target,p)!==best)throw Error("min-plus");
}
function actual(end) {
 const sieve=new Uint8Array(end+1);
 for(let p=2;p*p<=end;p++)if(!sieve[p])for(let j=p*p;j<=end;j+=p)sieve[j]=1;
 const bits=[];for(let p=3;p<=end;p+=2)if(!sieve[p])bits.push((p>>1)&1);
 const pre=new Int32Array(bits.length+1);for(let i=0;i<bits.length;i++)pre[i+1]=pre[i]+bits[i];
 return [26,58,122].map(D=>{
  const w=6,g=D-w,s=6,V=Array.from({length:g},(_,j)=>Number(col(s,j)));
  const ports=V.map((_,j)=>[j,0,1]), d=Array.from({length:64},(_,m)=>fold(s,BigInt(m),ports)), h=[];
  for(let i=0;i+D+w<=bits.length;i++)if(pre[i+w]===pre[i]&&pre[i+D+w]===pre[i+D]){
   let a=0;for(let j=0;j<g;j++)if(bits[i+w+j])a^=V[j];
   h[d[a]]=(h[d[a]]||0)+1;
  }
  return [D,h];
 });
}
return actual(10000000);
```
