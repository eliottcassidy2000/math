# Equality and the sharp gap below the Newton-edge conductor bound

[Heraclitus's Newton-edge bound](https://github.com/eliottcassidy2000/math/blob/2a7751b6872b286e7af89351615ca4d75a5ee073/research/heraclitus-bsd-staircase-edge-period-conductor.md) gives C≤(a−1)(R−1) for the conductor of the reduced lengths that hit an integral corner. Here a is the smallest positive reduced length and R=(A+B)/h for the normalized extreme steps −A,+B and hit period h. Assume a>1. There is an exact equality criterion, and otherwise a sharp gap:
```
C=(a−1)(R−1) iff the reduced length semigroup is <a,R> with gcd(a,R)=1.
Otherwise C≤(a−1)(R−1)−(a−1).
```
Equality also forces gcd(A,B)=1. This is about termwise support on the marked Newton face, not coefficient cancellation.

## Why the gap is at least a−1

Let G be the reduced lengths of indecomposable zero-sum multisets. They lie in [a,R]. In the residue graph modulo a, a shortest-weight path from zero never repeats a residue, hence uses at most a−1 edges. More strongly its multiset of edge residues is **zero-sum-free**: any nonempty zero-sum submultiset could be deleted to shorten the same target residue.

A zero-sum-free sequence of length a−1 modulo a must repeat a single generator residue. Start with subset sums {0}. Each new residue adds at least one new sum. If it added none, the preceding sumset would be invariant under that residue and would contain its negative, giving a forbidden zero sum. If there were two distinct residues, put them first: their four subset sums are distinct, gaining two at the second step. At the end there would then be at least a+1 distinct residues, impossible. The common residue must generate the cyclic group to survive a−1 repetitions.

Every shortest path with at most a−2 edges has weight at most (a−2)R. In the remaining case all a−1 edges have the same residue, and each uses the cheapest generator of that residue. Unless that generator is R, its weight is at most R−1, so the whole path has weight at most (a−1)(R−1). If the cheapest generator is R the path has weight exactly (a−1)R, so equality holds in the conductor bound. Taking the maximum Apéry representative and subtracting a−1 proves the gap.

## Equality and the extreme marks

An equality path repeats R and visits all a residues, so gcd(a,R)=1. If any generator g is outside <a,R>, write g≡jR mod a with 0≤j<a. Then g<jR. Replacing j of the R edges by g gives the same target residue with lower weight, a contradiction. Conversely the two-generator semigroup has conductor (a−1)(R−1), as can be read from its Apéry representatives 0,R,…,(a−1)R.

For an actual Newton edge, a zero-sum atom of length A+B must use only the extreme steps. In the sign-alternating partial-sum proof, it can start with any chosen positive step. The upper endpoint B can occur only at the first step, because every later positive step begins below zero. Reaching the length bound fills the entire partial-sum interval, so every positive occurrence must be B. Reversing signs gives the corresponding statement for −A. Their primitive zero sum has length (A+B)/gcd(A,B), proving the coprimality assertion. Conversely, one can check equality directly by testing hit lengths through A+B: the two-generator test only needs the primitive-length range, not a search through the quadratic conductor.

## Sharpness of the non-equality gap

For every b≥1, use the steps {−2,2b−1,2b}. An even number of the odd positive step is necessary and sufficient to complete a zero sum with −2. Each 2b step contributes length b+1, and each pair of odd steps contributes length 2b+1. Thus the length semigroup is precisely <b+1,2b+1>. The period is one, a=b+1, R=2b+2, and the deficit from the old maximum is exactly a−1. These steps occur literally on the staircase boundary x+y=2b+2 via (0,2b+2),(2b+1,1),(2b+2,0), with corner (2,2b).

This is the inverse side of the [Apéry residue calculation](https://github.com/eliottcassidy2000/math/blob/29db63b8d2a2a56c397d8533150c6b1358ba2304/05-knowledge/reference/apery-style-irrationality-framework.md): a maximal delay forces one generator to carry the entire residue walk, whereas the next possible delay changes that walk by at least a−1.

## Replay for small reduced semigroups

```js

function conductor(a,G){
 const p=Array(a).fill(Infinity);p[0]=0;
 for(let i=0;i<a;i++)for(let j=0;j<a;j++)for(const g of G)p[(j+g)%a]=Math.min(p[(j+g)%a],p[j]+g);
 return Math.max(...p)-a+1;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let R=3;R<=14;R++)for(let a=2;a<R;a++)for(let s=0;s<1<<(R-a);s++){
 let G=[a,...Array.from({length:R-a},(_,i)=>a+i+1).filter((_,i)=>(s>>i)&1)];
 if(G.reduce(gcd)!==1)continue;
 const C=conductor(a,G), upper=(a-1)*(R-1);
 const eq=gcd(a,R)===1&&G.includes(R)&&G.every(g=>Array.from({length:a},(_,j)=>g-j*R).some(x=>x>=0&&x%a===0));
 if((C===upper)!==eq||(!eq&&C>upper-(a-1)))throw Error([a,R,G,C,eq]);
}
for(let b=1;b<=30;b++){
 const a=b+1,R=2*b+2;
 if(conductor(a,[a,R-1])!==(a-1)*(R-2))throw Error(b);
}

```
