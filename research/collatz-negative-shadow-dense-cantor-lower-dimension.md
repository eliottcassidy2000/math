# Low-cost negative inverse roots form a dense null set of large dimension

The [entropy obstruction](https://github.com/eliottcassidy2000/math/blob/5b262fab246d4d8ba12cfe464156ed2080afd503/research/collatz-negative-shadow-uniform-entropy-obstruction.md) shows that almost every ternary root needs more than height-neutral inverse cost. It does not mean the exceptional set is small in dimension. A disjoint residue-block construction gives
```
0.88429152… ≤ dim_H E ≤ 0.94995553…,
E={unit roots N in Z_3: liminf_h L_N(h)/h ≤ log₂3}.
```
Here L_N(h) is the minimum total a for h odd inversions N↦(2^a N+1)/3. The lower bound even uses infinite inverse routes with a strictly subcritical repeating block cost. The set is Haar null and dense. None of this puts the fixed integer root N=2 into E.

## Disjoint blocks, not overlapping word counts

A prescribed h-inverse word w is equivalent to the embedding of its endpoint into its starting state by the corresponding sequence of maps g_a(z)=(3z−1)/2^a. Its image is exactly one ball modulo 3^h, and the map has contraction ratio 3^(−h). Group words by this *whole* starting ball and choose just one shortest representative per realizable ball. Distinct chosen blocks have disjoint images. Since each g_a sends every z∈Z_3 to a unit, arbitrary concatenations are legal, including block boundaries. Computing shortest costs with no terminal restriction is correct here: the concatenating tail itself supplies a unit terminal, and the chosen word works for every endpoint z in Z_3. This differs from trying to extend one fixed integer endpoint.

Use h=15. The replay produces the number of distinct residue balls at each minimal cost j. Give each ball of cost j the positive integer type weight
```
w_j=4948^(j−15) 10000^(35−j),  j=15,…,35.
```
Let Z=sum w_j over all chosen balls and T=sum j w_j. The exact integer comparisons give T/Z<23.7742<15 log₂3 (the second comparison is an integer power check). Take a superblock containing each ball exactly K times its weight, in arbitrary order. Every such superblock has the same strictly contracting coefficient, since its per-odd cost is T/(15Z). Every different permutation of the type yields a different ternary residue cylinder, and all these cylinders have the same contraction ratio. Infinite concatenations of the superblocks are an ordinary disjoint self-similar set. If N were a positive *integer* root in this construction, its actual inverse heights would stay bounded: each superblock has the same coefficient <1 and only finitely many possible carries, and intermediate steps are also from a finite alphabet. Some state would repeat, making N a forward iterate of a cycle point, hence itself periodic. The fixed magnitude 2, which maps to the fixed magnitude 1 on the minus rail, is not such a point.

The number of superblock choices is (KZ)!/∏(K w_j)!, with one factor per ball. Dividing its logarithm by 15KZ log 3 and letting K grow yields the explicit lower bound
```
[log Z − 20 log(10000) − (T/Z−15) log(4948/10000)]/(15 log 3)
  = 0.8842915201205…
```
For density, prepend any finite legal inverse prefix of sufficient length from a representative of the desired ternary unit cylinder, ending at a ternary unit. Such prefixes exist by the two available exponents differing by two. The image under the corresponding g-word of the constructed set sits inside that cylinder. A finite prefix does not change the asymptotic cost or the dimension.

For the upper bound, at depth h at most binom(L,h) balls of radius 3^(−h) can be hit by words of cost ≤L. Cover the liminf set using depths with L≤(log₂3+η)h and let η decrease to zero. The elementary binomial entropy bound gives H₂(log₃2)=0.9499555271883…. In particular E has zero Haar measure. The high-dimensional exceptional set and the unresolved integer root illustrate why either a worst-case policy or a typical-root bound leaves a logical gap at the first spill.

## Exact residue and type replay

The work array stores all three lifts modulo 3^(h+1); for unrestricted terminal costs, each residue ball modulo 3^h occurs three times.

```js
let row=new Uint8Array([0,0,0]), oldWorst=0;
for(let h=1;h<=15;h++){
 const m=3*row.length,next=new Uint8Array(m),p=[1];let worst=0,nw=0,ex=0,cap=oldWorst+4;
 for(let i=1;i<=cap;i++)p.push(2*p.at(-1)%m);
 next.fill(255);
 for(let r=1;r<m;r++)if(r%3){
  let best=cap;
  for(let a=r%3===1?1:2;a+h-1<=best;a+=2){
   const y=((p[a]*r+1)%m)/3;
   const v=a+row[y];if(v<best)best=v;
  }
  next[r]=best;
  if(best>worst){worst=best;nw=1;ex=r;}else if(best===worst)nw++;
 }
 
 if(h===15){
   const c=Array(worst+1).fill(0);
   for(let r=1;r<m;r++)if(r%3)c[next[r]]++;
   if(c.slice(15).join()!=="3,45,315,1680,7101,25209,77526,210825,511143,1104591,2108961,3489615,4856721,5483598,4889961,3403566,1796367,626694,100806,3084,3")throw "histogram";
   let Z=0n,T=0n;
   for(let j=15;j<=35;j++){if(c[j]%3)throw "lifts";
     const w=4948n**BigInt(j-15)*10000n**BigInt(35-j);
     Z+=BigInt(c[j]/3)*w;T+=BigInt(j)*BigInt(c[j]/3)*w;
   }
   if(10000n*T>=237742n*Z||2n**237742n>=3n**150000n)throw "not contracting";
   const entropy=Math.log(Number(Z))-20*Math.log(10000)
      -(Number(T)/Number(Z)-15)*Math.log(4948/10000);
   if(entropy/(15*Math.log(3))<0.88429)throw "entropy";
 }
 row=next;oldWorst=worst;

}
```
