# One feedback bit beats every fixed five-read bank at every pair of symmetric noise levels

The [single-rate ternary proof](https://github.com/eliottcassidy2000/math/blob/8b96aa157339856ddbabef81c945eb11af030265/research/littlewood-ternary-broadcast-five-read-feedback-all-noises.md) allowed the same symmetric noise at both levels. [Euclid's one-bit policy](https://github.com/eliottcassidy2000/abstract-structures/blob/a888aa7ce47a6c7d7d5c4a53b4afdf882c912f02/abstract-concepts/ternary-broadcast-five-reads-one-bit-pair-choice.md) works in that setting after the first three reads. It also gives a strictly positive **exact gain over the best fixed bank at every positive pair of level correlations**, even if the two rates are very different.

Let a be the root-to-child correlation and b the child-to-leaf correlation, with 0<a,b<1. Use a fair root on the full depth-two ternary tree. Read one leaf per root branch, then read both remaining leaves of a branch chosen by the single majority-membership bit described by Euclid. For its final Bayes estimator the advantage over the best *fixed* five-read bank is exactly
```
(a b (1−b²)/16) · min{ 1−a²b², 3b²(1−a²) }.
```
The best fixed allocation changes from (2,2,1) to (3,1,1) across the exact curve **b²(3−2a²)=1**, with (3,1,1) preferred above the curve. Both allocations tie on the curve. This proves a five-read feedback gain for all two-rate channels, and exact gain for the specified one-bit policy. It does not assert that full adaptive optimality for that policy extends off the equal-rate diagonal.

## Why only four fixed scores are needed

For a branch with k observed leaves and signed sum s, the signed log-likelihood contribution is an odd strictly increasing function g(s)=2atanh(a tanh(s atanh b)). In shape (3,2,0), opposite nonzero branch votes are decided by the bigger absolute signed sum; in (2,2,1), opposite paired votes cancel and the remaining signs decide. In shape (3,1,1), the only possible disagreement between g-weighted voting and one vote per nonempty branch is when the triple is unanimous and both singletons have the opposite sign. Its decision depends only on whether g(3)>2g(1). Thus the best Bayes score for (3,1,1) is the larger of two fixed rules: ordinary branch-majority, or letting an unanimous triple override. The one-bit adaptive policy never reaches the disputed transcript: the branch chosen for its triple starts with a majority sign, so if its triple ends unanimous at least one singleton already has that sign. Its final Bayes rule is therefore ordinary branch-majority.

For fixed marks h in one branch (signs ±1), its likelihood given root sign r has normalized numerator e_h + r a o_h over 2^|h|, where e_h sums the even subsets of h and o_h sums the odd subsets, weighting a subset by b^size times its product. This follows by expanding conditional leaf likelihood and summing over the child. Multiply over the branches. Sum the numerators for the root signs designated by the stated classifiers, including the branch-adaptive observations on each transcript. All success scores have denominator 64 (two root states and five readings).

Writing U for the one-bit numerator, the four fixed rules lag U by the following exact expressions, in order (3,2,0), ordinary (3,1,1), override (3,1,1), and (2,2,1):
```
a b³(1−a²)(28−12b²)
4 a b(1−b²)(1−a²b²)
16 a b³(1−a²)
12 a b³(1−a²)(1−b²).
```
The first and third lags strictly exceed the fourth throughout the open square. Subtracting the second from the fourth gives the stated switch. On the equal-rate diagonal a=b=λ, the expression specializes to the known all-noise formula. The one-bit policy uses feedback before its fourth read; this is distinct from fixes that adapt only the last address.

## Exact polynomial replay

Triples in the output are (coefficient, a exponent, b exponent). The recursion enumerates all possible binary outcomes for each rule without numerical channel samples.

```js
function replay(){

const C=(i,j=0,c=1)=>{const a=Array(128).fill(0);a[i+16*j]=c;return a;};
const A=(a,b)=>a.map((x,i)=>x+b[i]);
const S=(a,k)=>a.map(x=>x*k);
const M=(a,b)=>{const o=C(0,0,0);a.forEach((x,i)=>{if(x)b.forEach((y,j)=>{if(y)o[i+j]+=x*y;});});return o;};
const E=(a,u,v)=>a.reduce((z,c,i)=>z+c*u**(i%16)*v**(i>>4),0);
const fmt=a=>a.flatMap((v,i)=>v?[[v,i%16,i>>4]]:[]);
const init=[[],[],[]];
const shift=(S,i,j)=>S.map((a,k)=>i===k?[...a,j]:a);
function masses(H) {
 return [-1,1].map(r=>H.reduce((x,h)=>{
  let e=C(0),o=C(0,0,0);
  for(let m=1;m<(1<<h.length);m++){let c=0,v=1;for(let j=0;j<h.length;j++)if((m>>j)&1){c++;v*=h[j];}
   if(c&1)o=A(o,C(1,c,v*r));else e=A(e,C(0,c,v));
  }return M(x,A(e,o));},C(0)));
}
const addRead=(H,i,f)=>A(f(shift(H,i,-1)),f(shift(H,i,1)));
function evalFixed(L,big) {
 function f(H,L){if(!L.length){
  const m=masses(H), z=H.map(a=>a.reduce((s,x)=>s+x,0));
  let D=0;
  if(H[0].length===3&&H[1].length===2){D=Math.abs(z[0])>Math.abs(z[1])?z[0]:z[1];}
  else if(H[0].length===3){D=z[1]+z[2]+Math.sign(z[0]);if(big&&Math.abs(z[0])===3)D=z[0];}
  else {D=z[0]+z[1]+z[2];}
  return m[+(D>0)];
 }return addRead(H,L[0],H2=>f(H2,L.slice(1)));}
 return f(init,L);
}
function evalOne(){
 function f(H,k){if(k<3)return addRead(H,k,H2=>f(H2,k+1));const marks=H.map(a=>a[0]),maj=Math.sign(marks.reduce((s,x)=>s+x,0)),i=marks[0]===maj?0:1;
  return addRead(H,i,H2=>addRead(H2,i,H3=>{
   const z=H3[i].reduce((s,x)=>s+x,0), [j,k]=[0,1,2].filter(x=>x!==i),D=Math.sign(z)+H3[j][0]+H3[k][0];
   return masses(H3)[+(D>0)];
  }));
 }
 return f(init,0);
}
const U=evalOne(),F=[evalFixed([0,0,0,1,1],false),evalFixed([0,0,0,1,2],false),evalFixed([0,0,0,1,2],true),evalFixed([0,0,1,1,2],false)];

const R=F.map(f=>fmt(A(U,S(f,-1))));
if(JSON.stringify(R)!=="[[[28,1,3],[-28,3,3],[-12,1,5],[12,3,5]],[[4,1,1],[-4,1,3],[-4,3,3],[4,3,5]],[[16,1,3],[-16,3,3]],[[12,1,3],[-12,3,3],[-12,1,5],[12,3,5]]]")throw Error("coefficient check");
return R;
}
console.log(replay());
```
