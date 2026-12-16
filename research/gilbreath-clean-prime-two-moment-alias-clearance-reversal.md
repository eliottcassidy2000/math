# Actual clean-prime banks invisible to two moments, with a three-to-four clearance reversal

The [clean-tail inverse](https://github.com/eliottcassidy2000/math/blob/a3c3824d6f7d948f5a84c411db36e3f143a47ab7/research/gilbreath-clean-tail-inverse-hazard-polynomial.md) says two bins with m starting sites see the same bank exactly when their hazard polynomials agree at 0 through m. Here are two disjoint four-prime banks for the eleven-mark shift-30 wheel. They pass the exact two-site comparison but reverse their clearance preference when the entering count rises from three to four.

    A = {743, 761, 3037, 14207}
    B = {617, 1181, 1831, 21727}

Every prime exceeds the full half-offset span 335, so all sites and all eleven endpoints have distinct residues; each eligible count is p−11. In each bank use independently uniform endpoint-compatible residue choices. Exact single-site survival D(1) is 1580530919/1585441728 for both; exact two-site survival D(2) is 22795564/22937525 for both. Thus every initial count has the same resulting mean and variance for A and B. With one or two sites the *entire* resulting laws coincide.

For three entering sites, the clearance probability for B minus A is **1823/2756861129750 > 0**. For four it is **−2/12405875083875 < 0**: all four primes must delete at that depth, so this direction is also visible from 4! times the deletion-rate product. With more than four live sites neither tail can fully clear. If a common marked prefix gives probabilities p3 and p4 of entering with three and four sites, the exact overall difference is

    (1823/2756861129750) p3 − (2/12405875083875) p4.

Thus the winner is decided only by the ratio of those two count buckets, not by their mean or variance. In particular B wins iff 4p4 < 16407p3. This is a genuine CRT comparison using eight distinct primes.

## How to find the collision without comparing all four-prime sets

First group two-prime banks by exact D(1). For each equal-mean swap within a group, record its oriented D(2) ratio. If two disjoint swaps have the same ratio, perform one forward and the other backward. Both D(1) and D(2) now cancel. In this case the two swaps, written as eligible denominators, are:

    (732,3026) versus (606,21716)
    (1170,1820) versus (750,14196)

Both oriented ratios are exactly 1327140/1327139. The construction makes no claim about minimum possible prime cap. The short replay verifies everything without repeating the search.

```js

const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const red=(n,d)=>{let g=gcd(n,d);return[n/g,d/g]};
const plus=([a,b],[c,d])=>red(a*d+c*b,b*d);
const scale=([a,b],x)=>red(a*BigInt(x),b);
const eq=(x,y)=>x[0]===y[0]&&x[1]===y[1];
const D=(bank,k)=>red(bank.reduce((z,a)=>z*BigInt(a-k),1n),bank.reduce((z,a)=>z*BigInt(a),1n));
const clear=(bank,m)=>{let r=[0n,1n],b=1;for(let k=0;k<=m;k++){r=plus(r,scale(D(bank,k),k%2?-b:b));b=b*(m-k)/(k+1)}return r;};
const A=[732,750,3026,14196],B=[606,1170,1820,21716];
for(let p of [...A,...B].map(a=>a+11))for(let d=2;d*d<=p;d++)if(p%d===0)throw Error("prime");
if(!eq(D(A,1),[1580530919n,1585441728n])||!eq(D(A,1),D(B,1))||
   !eq(D(A,2),[22795564n,22937525n])||!eq(D(A,2),D(B,2)))throw Error("moments");
for(const [m,w] of [[3,[1823n,2756861129750n]],[4,[-2n,12405875083875n]]])
 if(!eq(plus(clear(B,m),scale(clear(A,m),-1)),w))throw Error("reversal");
console.log("eight primes, two equal moments, both signs verified");

```
