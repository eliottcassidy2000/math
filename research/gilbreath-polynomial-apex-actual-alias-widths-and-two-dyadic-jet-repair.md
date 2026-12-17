# Actual polynomial-apex aliases at six, seven, nine and ten sites

In the [signed-measure model of eventual polynomial apex reads](https://github.com/eliottcassidy2000/math/blob/12798b8a4d60a019384b4bb0a4557d288a9eaabe/research/gilbreath-full-polynomial-apex-jet-dyadic-rigidity-and-first-alias.md), distinct five-site consecutive prime shapes can agree on all polynomial transforms. The phenomenon also occurs at widths **6, 7, 9, and 10**:

| Width | Two starting primes | Shared signed measure (offset : coefficient) |
|---:|---|---|
| 6 | 47, 83 | 0:−1, 6:1, 20:1, 24:−1 |
| 7 | 193, 277 | 0:1, 4:−2, 6:1, 30:−1, 34:2, 36:−1 |
| 9 | 5039, 9839 | 0:1, 20:−2, 48:2, 62:−2, 68:1 |
| 10 | 7523, 9413 | 0:−1, 6:1, 50:1, 54:−1 |

The lists in the replay are actual consecutive primes, checked individually by exact trial division over each span. As before, equal outputs are for the **centered relative shapes** subsequently translated to a common formal P; they are not a claim that the readings taken at the two actual starts are equal. The width-ten pair loses six of its ten sites. Its retained size 4 is the exact Lucas lower bound.

## Small-width support minima on general increasing inputs

Lucas forces at least 2^popcount(n−1) nonzero coefficients at width n. At widths 6,7,10 this is sharp; witnesses are supplied below. At widths 5 and 9 the Lucas bound is 2 but the true minimum is **3**. The endpoints always both have coefficients of absolute value 1, as each has one route to the apex. If these were the only nonzero coefficients, they would be opposite because total mass is zero. The linear apex would then be the full endpoint span. But applying the absolute difference once gives gaps, whose maximum is strictly less than that span; every further row remains bounded by that same maximum. This excludes two-site support whenever n≥3. In particular it improves the Lucas bound by one whenever n−1 is a power of two and n≥3. The examples at 5 and 9 show sharpness there, not for every larger such width.

The synthetic width-seven minimal support is strictly smaller than the six-site support of the actual-prime alias shown above. This is another reason not to infer a physical prime classification from Pascal masks alone.

## A universal two-jet repair

At arbitrary width n, let m be the largest power of two at most n. Read the full polynomial apex jet on the first m sites and on the last m sites. Each jet determines the ordered offsets of its own block by dyadic support. Since 2m≥n, the blocks cover every site. If the jets were each centered separately, their overlap has known length 2m−n≥1; align that common ordered subsequence and recover the relative translation. It is enough to use degree 2m−1 in each jet by the signed-measure result (not one numerical evaluation). On dyadic n one of these jets is redundant. At the displayed nondyadic examples replacing the pair by one full-width jet is not valid even at unlimited degree.

This retains overlapping *physical* positions as in [selective triangle banks](https://github.com/eliottcassidy2000/math/blob/f2f94aa057181294d6f6b12fa98675ec2fcbf81e/research/fano-heptagon-selective-triangle-erasure-minima.md), differs from [first-row eta inversion](https://github.com/eliottcassidy2000/math/blob/4b78f1a5a061dbb8f946158b1c6171d07a869cac/research/gilbreath-eta-coarse-anchor-bits-and-first-row-inverse.md), and shares the boundary discipline of the [named tournament return](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1882cf39477e68f642437f05b67911587c8c238c/sources/project11-binary-tournament-unordered-shore-deletion-audit.md). It does not give a leading-wall proof or a characterization of every non-dyadic width.

```js
const actual=[{"n":6,"A":{"P":47,"x":[0,6,12,14,20,24],"v":[-1,1,0,0,1,-1],"ties":true},"B":{"P":83,"x":[0,6,14,18,20,24],"v":[-1,1,0,0,1,-1],"ties":true}},{"n":7,"A":{"P":193,"x":[0,4,6,18,30,34,36],"v":[1,-2,1,0,-1,2,-1],"ties":true},"B":{"P":277,"x":[0,4,6,16,30,34,36],"v":[1,-2,1,0,-1,2,-1],"ties":true}},{"n":9,"A":{"P":5039,"x":[0,12,20,38,42,48,60,62,68],"v":[1,0,-2,0,0,2,0,-2,1],"ties":true},"B":{"P":9839,"x":[0,12,18,20,32,44,48,62,68],"v":[1,0,0,-2,0,0,2,-2,1],"ties":true}},{"n":10,"A":{"P":7523,"x":[0,6,14,18,24,26,36,38,50,54],"v":[-1,1,0,0,0,0,0,0,1,-1],"ties":true},"B":{"P":9413,"x":[0,6,8,18,20,24,26,48,50,54],"v":[-1,1,0,0,0,0,0,0,1,-1],"ties":true}}];
const synthetic=[[5,3,[0,18,29,52,57],[-1,0,2,0,-1]],[6,4,[0,5,28,50,80,87],[1,-1,0,0,-1,1]],[7,4,[0,13,30,31,56,67,79],[-1,0,3,0,-3,0,1]],[9,3,[0,14,20,30,55,71,73,80,110],[1,0,0,0,-2,0,0,0,1]],[10,4,[0,2,25,45,50,56,58,72,98,101],[1,-1,0,0,0,0,0,0,-1,1]]];
function signed(x){
 const n=x.length,P=x.map(u=>Array.from({length:n},(_,k)=>BigInt(u)**BigInt(k)));
 let V=x.map((_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
 while(V.length>1)V=V.slice(1).map((a,i)=>{
  const w=a.map((u,j)=>u-V[i][j]);
  for(let k=0;k<n;k++){
   const s=w.reduce((t,u,j)=>t+BigInt(u)*P[j][k],0n);
   if(s)return s>0n?w:w.map(v=>-v);
  }
  return w;
 });
 return V[0];
}
function prime(n){if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true;}
for(const {n,A,B} of actual){
 const read=o=>{
  const v=signed(o.x), full=[];
  for(let j=0;j<=o.x.at(-1);j++)if(prime(o.P+j))full.push(j);
  if(full.join()!==o.x.join()||n!==v.length||v.join()!==o.v.join())throw Error(o.P);
  return o.x.flatMap((x,j)=>v[j]?[x,v[j]]:[]).join()
 };
 if(A.x.join()===B.x.join()||read(A)!==read(B))throw Error(n);
}
for(const [n,k,x,v] of synthetic){
 const q=signed(x);
 if(q.join()!==v.join()||q.filter(Boolean).length!==k)throw Error(n);
}
```
