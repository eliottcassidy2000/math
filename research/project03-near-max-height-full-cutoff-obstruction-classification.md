# The exact full-height obstruction one below maximum projective distance

Generalize [Hardy's unique-deep-dyadic threshold](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f6b3227a53d503096d86720502713d2026706dac/sources/hardy-project03-near-max-height-unique-deep-dyadic.md) to all composite moduli for the question of whether *any* height can be saved. Let N be composite, p its least prime factor, k its exponent, and K the largest exponent of any factor. Let D be the [full-bank minimum distance](https://github.com/eliottcassidy2000/abstract-structures/blob/ce7156c1ff51de40098729c98db636c32038fa2e/research/project03-projective-gate-erasure-and-full-distance-laws.md). Then
```
Distance D−1 still requires full height N/p
    iff N is squarefree, or p is odd and k=K.
```
Otherwise height at most N/p−1 suffices. This classifies exactly when saving even one unit is possible; it does not give the exact smaller threshold in all saving cases. E.g. at 36 distance D−1 needs height 12 by finite enumeration, rather than 18, and the tied ternary factor makes the unique-deep-binary prediction 9 inapplicable.

## Proof

The [composite height theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2d43a5886cff3fd768685b7af35588e08b0095c0/sources/project03-affine-mark-height-all-composite-moduli.md) says the full-level singleton masks of height H=N/p are exactly the marks with a coordinate of additive order p. All proper-divisor masks have height <H: for a composite divisor m≤H their height is at most m/2, and for a prime divisor m≤H the cutoff is floor(sqrt(m))<H. Thus the bank at height H−1 is precisely the full bank minus those extremal singleton masks. In the full bank all distances are even. Only a pair at distance D can fall below D−1 after losing at most two of its distinguishing masks. Such pairs are exactly bottom siblings in one coordinate whose depth is K. Therefore the obstruction is an edge of this closest-pair graph joining two extremal singleton masks.

In CRT charts, consider one orientation of the extremal axes, i.e., the first coordinate has order p. At all primes other than p it is zero, so the local direction is the same axis. If k=1 the p-local coordinate is nonzero and gives p directions forming one root sibling clique. If k≥2 the other coordinate is a unit at p, and the p-local directions are [u p^(k−1):1] for u nonzero mod p. They all have the same parent, and are a sibling clique of size p−1. The second orientation swaps coordinates. Thus within either axis family there is a closest edge exactly when k=K and the clique has at least two members. For K=1 this always holds, for K≥2 it requires p odd.

There is no cross-orientation closest edge when K≥2. The two orientations have opposite axes at every prime other than p. Opposite axes at a maximal-depth prime are not bottom siblings, since they already differ at depth one. A closest edge could therefore only vary p and would require all other prime coordinates equal, impossible if there is another prime. If N is a pure p-power of depth at least two, the two orientations also reduce to different p-local axes at depth one, so again are not siblings. This proves the equivalence.

For any candidate height that already reads all proper masks, the exact test is stronger: on every bottom-sibling line of every deepest coordinate, its *second-largest* full-cell height must be within the cutoff. This retains the ordered second mark and supplies an inexpensive exact search in mixed cases. There is no claim about the specific Lean angle or a reconstructed shtuka.

```js
function analyze(N){
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 let fac=[],m=N;
 for(let p=2;p<=m;p++){if(m%p)continue;let k=0,P=1;while(m%p===0){m/=p;k++;P*=p;}fac.push({p,k,P});}
 const G=Array.from({length:N},(_,i)=>gcd(i,N));
 const inv=(a,m)=>{let x=1;while(a*x%m!==1)x++;return x;};
 for(const f of fac){const {p,P}=f;f.inv=Array.from({length:P},(_,i)=>i%p?inv(i,P):0);}
 const heights=new Map, repr=new Map;
 for(let x=0;x<=Math.floor(N/2);x++)for(let y=-Math.floor(N/2);y<=Math.floor(N/2);y++){
 if(gcd(gcd(x,Math.abs(y)),N)>1)continue;
 const key=fac.map(({p,P,inv})=>{const a=x%P,b=(y%P+P)%P;return a%p===0?P+(a*inv[b])%P:(b*inv[a])%P;}).join();
 const h=Math.max(x,Math.abs(y));if(h<(heights.get(key)??Infinity)){heights.set(key,h);repr.set(key,[x,y]);}
 }
 const K=Math.max(...fac.map(z=>z.k));let best=0,examples=[];
 for(let j=0;j<fac.length;j++)if(fac[j].k===K){
  const {p,P}=fac[j],lines=new Map;
  for(const [key,h]of heights){const a=key.split(",").map(Number);
  const z=a[j];a[j]=P===p?0:(z>=P?P:0)+(z%P)%(P/p);
  const tag=a.join();let R=lines.get(tag)??[];R.push([h,key]);lines.set(tag,R);}
  let hi=0,ex=[];
  for(const R of lines.values()){R.sort((a,b)=>b[0]-a[0]);if(R[1][0]>hi){hi=R[1][0];ex=R;}}
  examples.push([p,hi,ex.map(([h,key])=>[h,key,repr.get(key)])]);best=Math.max(best,hi);
 }
 return [N,best,Math.max(...heights.values()),fac];
}
for(let N=4;N<=180;N++){
 const [n,runner,H,fac]=analyze(N),{p,k}=fac[0];
 if(fac.length===1&&k===1)continue;
 const K=Math.max(...fac.map(x=>x.k));
 if(H!==N/p||(runner===H)!==(K===1||(p>2&&k===K)))throw Error([N,runner,H,p,k,K]);
}
```
