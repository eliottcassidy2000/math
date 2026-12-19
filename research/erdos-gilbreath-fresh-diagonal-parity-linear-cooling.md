# Fresh diagonal parity gives linear cooling on fair tapes

**Proved: deterministic path criterion, linear high-probability bound for a fair parity tape, and an exact finite sufficient check on one actual prime edge.** This does not assume or establish that real prime gaps have fair parity. Start with the [ordered hot-path certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/385b1c554f42cd5504c5514b39f9b12764785b95/abstract-concepts/gilbreath-ordered-hot-path-cooling-265-appends.md) and the [marked staircase address](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md). Instead of discarding correlations at each segment boundary, use the diagonal coordinate to see why the successive marked reads carry distinct fresh bits.

## The independent coordinate is time minus column

Let the given edge be binary from the entrance onward, with b(t) its successive bits. From k arbitrary integer entrance heights in [0,H], H≥2, update x_j(t+1)=|x_j(t)−x_(j−1)(t)|, with x_0(t)=b(t). Write e_j=x_j mod 2. The parities always satisfy e_j(t+1)=e_j(t)+e_(j−1)(t) over F₂, even for hot integer cells. For a fixed entrance parity assignment and t≥i, e_i(t) contains b(t−i) with coefficient 1, and every other boundary bit it uses is older. This follows by induction, taking the newest bit from the left parent.

Trace any hot terminal backwards through its larger parent. It stays hot, does not enter column zero, and on the forward path the sibling heights sum to at most H−2. Say it starts in column r and ends in column j at time T. Every step is vertical or moves outward by one; there are j−r outward steps. At a vertical update of column u at time t, the sibling parity is e_(u−1)(t), with newest boundary address t−u+1. That address advances by one at each vertical step and is unchanged by an outward step. Thus the nonnegative vertical addresses are exactly 0,...,T−j when T≥j−1: independently of where the path switches. Ignore the remaining vertical reads and all outward tolls. If every such marked path and phase has more than H−2 ones in its nonnegative vertical reads, the whole strip is binary at T. All ordered apices follow if T fits in the old suffix, by binary closure of the remaining triangular corner.

For fair independent b, the reads on any *fixed* path and entrance parity are independent fair bits: ordered by their newest address, the read matrix is triangular with diagonal 1. By a union bound over the 2^k entrance parities, at most k possible launch columns, and subsets of at most k−1 switching times, the failure probability is at most
```
k * 2^k * sum_{s=0}^{k-1} binom(T,s)
        * 2^{-(T-k+1)} * sum_{h=0}^{H-2} binom(T-k+1,h).
```
Here T≥k−1, and replacing j by k only enlarges the binomial lower tail. The bound already covers inputs chosen after seeing the entire boundary. With T=16(H+k), the two binomial sums have exponents at most .34T and .36(T−k+1), by the binary entropy bound at 1/16 and 1/15. Since log₂k+k≤2(H+k) and T−k+1≥15(H+k), the failure probability is at most 2^{−2(H+k)}. Integer binomial checks give probability below 2^{-40} already at (H,k,T)=(64,250,2012), (64,1000,6571), (64,3000,18433); no optimality is claimed. The linear order cannot improve: set the last entrance to H and the others to 0. A bit from the boundary cannot affect the last column before time k, and earlier columns remain binary. The last column cannot cool before time k+H−2 for *any* boundary.

The right-edge parity of a finite half-gap tape is itself a unit-triangular Pascal transform of the reversed input parity. Thus independent fair **top** parities also give a fair word at each fixed right-edge segment. A height-defined entrance D need not be independent of the parities; one may union bound over prospective entrances, not condition on a selected D. More generally, if a distribution on the T-bit word gives every word mass at most 2^{q−T}, its failure probability is bounded by 2^q times the displayed bound. To transfer to primes one needs a bound on the actual anchored path reads (or a sufficiently strong distributional substitute); long translated even runs alone cannot establish such a bound. This argument also says nothing about uniformly controlling actual next gaps.

## Deterministic fixed-phase envelope

For the explicit prime checkpoint one can keep the same phase across the full strip. With x_j=2v_j+e_j and upper bounds U_j on v_j, the rigorous update of the upper envelope is
```
U_j' = max(0,
           U_j     − (1−e_j)e_(j−1),
           U_(j−1) − (1−e_(j−1))e_j).
```
Indeed the half of the absolute difference is the maximum of the floors of the two signed differences divided by two; each floor is bounded by setting its subtracted quotient to zero. Start U_j=floor((H−e_j)/2), U_0=0. Retaining the shared phase makes this a single max-plus calculation per phase, not a separate minimization per path segment. It is an upper bound, not an exact range: at H=3, k=2, boundary 1010, all 16 height pairs cool but one envelope remains hot.

For the actual old edge through 299,903, its first binary suffix starts at absolute depth 8. At cap 64, this envelope cools widths 7, 15, and 16 by absolute depths **196, 252, and 267**, spending just 97, 128, and 134 boundary ones. At width 15 the independent-segment cutoff is relative depth 363; the fixed-phase envelope needs relative depth 244. This is a common-depth guarantee, not a sharp earliest cooling time or a new all-width record.

```js
function bound(H,k,T){
 const S=(n,r)=>{let c=1n,s=1n;for(let i=1;i<=r;i++){
  c=c*BigInt(n-i+1)/BigInt(i);s+=c;
 }return s;};
 const m=T-k+1;
 return ((BigInt(k)*S(T,k-1)*S(m,H-2))<<BigInt(k+40)) < (1n<<BigInt(m));
}
for(const [k,T] of [[250,2012],[1000,6571],[3000,18433]])
 if(!bound(64,k,T))throw Error('probability');

const X=299903,A=new Uint8Array(X+1),P=[];
for(let p=2;p<=X;p++)if(!A[p]){
 if(p>2)P.push(p);for(let j=p*p;j<=X;j+=p)A[j]=1;
}
const B=new Uint8Array(P.length-1);
for(let n=0;n<B.length;n++){
 let c=(P[n+1]-P[n])/2;
 for(let j=0;j<=n;j++){const a=c;c=Math.abs(c-B[j]);B[j]=a;}
}
const D=1+B.findLastIndex(x=>x>1);
if(D!==8)throw Error('entrance');
function depth(k,H){
 let latest=D;
 const e=new Uint8Array(k),u=new Uint8Array(k);
 for(let mask=0;mask<2**k;mask++){
  for(let j=0;j<k;j++){e[j]=(mask>>j)&1;u[j]=(H-e[j])>>1;}
  let t=D;
  for(;t<B.length;t++){
   let p=B[t],v=0,hot=0;
   for(let j=0;j<k;j++){
    const q=e[j],a=u[j];
    e[j]=q^p;u[j]=Math.max(0,a-((1-q)&p),v-((1-p)&q));
    hot|=u[j];p=q;v=a;
   }
   if(!hot)break;
  }
  latest=Math.max(latest,t+1);
 }
 return [latest,B.slice(D,latest).reduce((a,b)=>a+b,0)];
}
for(const [k,t,w] of [[7,196,97],[15,252,128],[16,267,134]])
 if(depth(k,64).join()!==[t,w].join())throw Error('checkpoint');
```
