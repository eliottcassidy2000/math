# The exact-sixteenth family has complementary factors 3t and 21t−1

For the [fixed-radius one-runner CRT clock](https://github.com/eliottcassidy2000/math/blob/f3d3029e6299b952c187afc415044c0fcfb2bd71/research/lonely-runner-single-crt-exact-sixteenth-unbounded-smith.md) with registers P=40t−3 and L=32t−2, the bad bank's cyclic quotient has order 3t. The **safe** bank instead has one cyclic factor **21t−1** and all its other factors are units. Their nonunit orders are coprime at every t. Taken together the two banks are saturated.

Consequently the safe mask alone has arbitrarily deep torsion at any prime other than 3 and 7, at exactly radius 1/16, while the bad mask is a unit bank at that same prime. In particular any positive binary-loss depth is realizable entirely on the safe side: choose t to make 21t−1 have the requested valuation, which forces t odd and hence 3t odd. The two-bank rule differs from the [non-split kernel in joined orbit windows](https://github.com/eliottcassidy2000/abstract-structures/blob/044778f2378f6533a210d82872ac50782c884325/abstract-concepts/runner-safe-bank-canonical-kernel-odd-orbit-inflation.md): here it is a different one-runner family and a different carrier.

## Keep edge count along with length when taking complements

For each circular interval of length q, the complementary interval reverses the endpoint edge and has length L−q. In the **original edge orientation**, therefore, its signed length is q−L. Along a closed walk the complementary winding equals the raw winding minus the signed count of original edges. So the raw winding alone is not enough to transfer to the complement.

Use the same high-band forest as in the linked raw proof: the core labels are 0≤r<30t−2, and in the component indexed by x mod 2t the core is r=x+2tj; the top cap r=30t−2+x is attached to base x. Besides the raw length potential, give each orientation of a high edge count +1. The resulting signed-count potential on the core is −j, and on the top cap is +1. This potential lets us collapse the forest while remembering how many original edges a quotient arc uses.

Every low edge gives an arc x→x−1 modulo 2t. For the top-cap low edge its target is 20t−1+x, so the count after contraction is 1+1+(10−1_{x=0}) = 12−1_{x=0}. For a core low edge r→r+22t−1 the same count follows from subtracting the two core potentials. Thus parallel quotient arcs have equal raw length **and** equal edge count, with no independent complementary winding. The fundamental quotient cycle has raw winding 3t and original signed count

    sum_{x=0}^{2t−1} (12−1_{x=0}) = 24t−1.

Its complementary winding is 3t−(24t−1)=−(21t−1). The endpoint graph stays connected under reversal, so the [winding Smith formula](https://github.com/eliottcassidy2000/math/blob/c0aa1dabc18a6cec8c76bcd2761d108475b51eb6/research/lonely-runner-crt-interval-tensor-smith-winding.md) gives exactly one factor 21t−1. Coprimality with 3t follows from 21t−1=7(3t)−1. Equivalently a single complementary row supplies the primitive constant once paired with its raw row, so the combined read repairs the last factor directly.

For any fixed p not in {3,7}, 21 is a unit modulo p^s for every s. Thus one congruence on t, and avoidance of its unique lift to the next power, gives exact p-valuation s on the safe side. For p=3,7 the safe factor is always a unit. Independent valuations at distinct eligible primes can be imposed by CRT. No such step changes the radius.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const mod=(a,n)=>(a%n+n)%n;
function get(P,L,safe=false){let inv=1;while(inv*P%L!==1)inv++;const K=Math.floor((P*L-1)/16),G=Array.from({length:L},()=>[]);let counts={};for(let r=0;r<P;r++){let a=Math.ceil((-K-r)/P),b=Math.floor((K-r)/P),q=b-a+1;if(q<=0)continue;let s=mod(inv*r+a,L),t=(s+q)%L;if(safe)q-=L;G[s].push([t,q]);G[t].push([s,-q]);counts[q]=(counts[q]??0)+1;}
 const v=Array(L).fill(null);let h=0;
 for(let i=0;i<L;i++)if(v[i]===null){v[i]=0;let A=[i];for(const x of A)for(const [y,k] of G[x])if(v[y]===null){v[y]=v[x]+k;A.push(y);}else h=gcd(h,(v[x]+k-v[y])/L);}
 return {h,counts};
}

for(let t=1;t<=256;t++){
  const P=40*t-3,L=32*t-2;
  if(get(P,L).h!==3*t||get(P,L,true).h!==21*t-1||gcd(3*t,21*t-1)!==1)
    throw Error(String(t));
}
```

This is the complete complementary calculation for the fixed-radius single-runner family, not a claim about the defect of an arbitrary union of runners.
