# The weight-three fence join stays hidden with probability about one third

Existing [integer inventory collisions](https://github.com/eliottcassidy2000/math/blob/6c4d7784f62d62c71e38737d68a9a0ec1c083c7f/research/hardy-gilbreath-fence-inventory-hides-one-named-join.md) show that the weight-three choice cannot be reconstructed from total named prime edits. The [small-chart error floor](https://github.com/eliottcassidy2000/math/blob/55a3b829c0afe3c64cd224ab08c37af9b02b2cb6/research/nemenyi-gilbreath-fence-integer-readout-error-floor.md) can be raised by retaining the large full chart as noise. For a uniform minimum tree, let E* be the best error probability for inferring whether its weight-three edge moves 61 or 71 from the full vector of integer edit totals. Then
```
 1825164585781961 / 5699868278390784  ≤ E*
    ≤ 2763266142794609212954811 / 8513403514749834724638720 .
```
Numerically this is **32.021% to 32.458%**. Without any read the error is 1/3. The interval is a bracket, not a claim to know E* exactly.

For the lower bound supply an oracle that reveals all tree choices in the restricted 18-chart and at weights above two except for the hidden weight-three choice. Subtract the known contributions. The remaining noise is the independent 24-, 10-, 4-, and 3-chart integer count vectors. The prior probabilities for the hidden additions e61 and e71 are 1/3 and 2/3. If P is the remaining unnormalized count polynomial, the oracle Bayes risk is exactly
```
sum_v min(P[v−e61], 2 P[v−e71]) / (3 P[1]).
```
For the 24-chart use the [six-pair tetrahedral polynomial](https://github.com/eliottcassidy2000/math/blob/42c67d0d78518dc1a54ba8eaaee59335d64fd945/research/erdos-gilbreath-full-fence-six-pair-tree-law.md), substituting w_ij=x_i x_j to count prime edits instead of named swaps. For the small components enumerate edge subsets that are spanning trees. This leaves 96,820 possible noise vectors; the two hidden choices together make 103,660 reports, of which 89,980 overlap. The exact overlap weighted by min gives the lower endpoint. Revealing other choices only improves the decoder, so this is a valid lower bound without the oracle too. Using only the 24-chart as noise gives the weaker but still strong 31.731% lower bound.

For the upper bound read only the contrast X61−X71. At every quotient except weight three, give an edge with prime set S weight x^(1+1[61∈S]−1[71∈S]); then apply the weighted cofactors and exact interpolation from the [full marginal replay](https://github.com/eliottcassidy2000/math/blob/2d8937c215d9883ae43b6251f781afe1e713c09a/research/hadamard-gilbreath-fence-complete-prime-marginals.js), with polynomial degree at most twice its vertex count minus two. The product coefficient P_j is indexed by 59 plus the contrast before the hidden addition. For the report j the two unnormalized weighted likelihoods are P_(j−1) and 2P_(j+1). Taking their minimum and summing gives the upper endpoint. The optimal contrast-only decoder chooses the rarer 61 alternative precisely on positive-probability reports with X61−X71≥−7, with ties resolved toward 71. All exact sums use integer coefficients.

## Oracle replay

The exponents are stored as base-64 packed count vectors for the named primes (41,53,61,71,37,47,67). No total in any coordinate reaches 64. The small-chart arrays below are [the census](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md) projected to the spanning-tree coefficient vectors. The factor polynomial keeps an irrelevant common scalar; the risk divides it out.
```js
function oracle(extra=[]) {
 const m=(...ks)=>new Map(ks.map(k=>[k,1n])), C=[1,64,4096,262144,64**4,64**5,64**6], Z=()=>new Map, gen=[], w=[];
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)gen.push([i,j]),w.push(m(C[i]+C[j]));
 const mul=(a,b)=>{const r=Z();for(const [i,x] of a)for(const [j,y] of b)r.set(i+j,(r.get(i+j)??0n)+x*y);return r;};
 const lin=(a,b,c=1n)=>{const r=new Map(a);for(const [i,y] of b){let x=(r.get(i)??0n)+c*y;if(x)r.set(i,x);else r.delete(i);}return r;};
 const scale=(a,c)=>lin(Z(),a,c), sum=(...a)=>a.reduce((x,y)=>lin(x,y),Z());
 const lap=Array.from({length:4},()=>Array.from({length:4},Z));
 for(const [k,[i,j]] of gen.entries()){lap[i][i]=lin(lap[i][i],w[k]);lap[j][j]=lin(lap[j][j],w[k]);lap[i][j]=lap[j][i]=scale(w[k],-1n);}
 const D=(A)=>[0,1,2].reduce((s,i)=>lin(s,mul(A[0][i],lin(mul(A[1][(i+1)%3],A[2][(i+2)%3]),mul(A[1][(i+2)%3],A[2][(i+1)%3]),-1n))),Z());
 const W=scale(sum(...w),2n),d=D(lap),e=D(lap.slice(0,3).map((v,i)=>v.slice(0,3).map((z,j)=>lin(i===j?W:Z(),lin(z,v[3],-1n),-1n))));
 const A=sum(w[0],w[5]),B=sum(w[1],w[4]),F=sum(w[2],w[3]),f=sum(mul(A,B),mul(A,F),mul(B,F));
 let P=W;for(const x of [d,d,d,e,e,e,f,f])P=mul(P,x);
 for(const factor of extra)P=mul(P,factor);
 if([...P.values()].some(x=>x<=0n))throw Error("coefs");
 const total=[...P.values()].reduce((a,b)=>a+b,0n), reports=new Set([...P.keys()].flatMap(k=>[k+C[2],k+C[3]]));
 let risk=0n,overlap=0;
 for(const k of reports){const a=P.get(k-C[2])??0n,b=2n*(P.get(k-C[3])??0n);risk+=a<b?a:b;if(a&&b)overlap++;}
 let gcd=(a,b)=>b?gcd(b,a%b):a,g=gcd(risk,3n*total);
 return {total:String(total),risk:[String(risk/g),String(3n*total/g)],prob:Number(risk)/Number(3n*total),hist:P.size,reports:reports.size,overlap};
}

const data=[[[146080014336,"1"],[145006534656,"4"],[213725749248,"1"],[143933054976,"4"],[212652269568,"2"],[145006276608,"1"],[143932796928,"2"],[212652011520,"1"],[146063499264,"6"],[144990019584,"12"],[213709234176,"4"],[143916539904,"8"],[212635754496,"4"],[144989761536,"4"],[143916281856,"4"],[212635496448,"2"],[147136978944,"1"],[214782713856,"1"],[146063241216,"1"],[213708976128,"1"]],[[137439485952,"2"],[68720013312,"1"],[68720271360,"1"]],[[68720005120,"1"]]];
const r=oracle(data.map(p=>new Map(p.map(([k,c])=>[k,BigInt(c)]))));
if(r.risk.join("/")!=="1825164585781961/5699868278390784")throw Error("oracle");
console.log(r);
```

This compares ways of reading a random optimal CRT repair tree, not ways of locating actual prime runs.
