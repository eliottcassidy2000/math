# Second-height multiplicities for binary Smith areas

This extends [Shannon's first-height count](https://github.com/eliottcassidy2000/math/blob/a353f0f5b109c459e137d943b07395423a768e8b/research/marked-smith-noncoprime-binary-areas-torsion-semigroups.md) and [Euler's exact-period support](https://github.com/eliottcassidy2000/math/blob/07bb7d80f07c723d00667ae20d7137448d74bb13/research/marked-smith-binary-all-deficits-at-exact-period.md). Fermat's [few-ones enumerators](https://github.com/eliottcassidy2000/math/blob/7df05886473886942676574b1551fbb04289498a/research/marked-smith-binary-three-four-five-ones-area-enumerators.md) count in a different direction.

For a primitive marked binary lightest-prefix word of length n and weight k put g=gcd(n,k), a=k/g, b=n/g. Use the known additive monoid dictionary inside G=Z²/<(n,k)>, with height aj−bs. Choose a height-one lift so G=Z×C_g. Marked elements [1,0], [−1,−1] must be retained; their heights are a,b−a. Denote by R_i their respective residue set in layer i.

## Counting, including the first pair-sum interaction

For area deficit δ<2g all heights ≥3 are full: a hole at height F requires g(F+1)≤2δ by pairing x with (F,h)−x. Let D be the set of layer-two holes and B the retained layer-one residues. Layer zero retains only the identity. Thus the exact primitive enumeration in this whole band is
```
[z^(2g−1+|D|−δ)] I_D(z), summed over D⊆C_g\R_2,
I_D(z) = sum z^|B| over independent B of Γ_D containing R_1,
Γ_D has the reflections x↔h−x for all h∈D (fixed points are loops).
```
Necessity is the single sumset restriction (B+B)∩D=∅. Sufficiency holds because every other sum of positive retained heights is in a full layer. Independence uses the actual marked residues, not just their number. Exact period n/s follows by the same computation on the primitive pair (n/s,k/s) at deficit δ/s. Changing height-one lift translates B by a residue and D by twice that residue, preserving the formula.

If D is nonempty, any one reflection permits at most floor(g/2) retained residues. Consequently δ≥g−1+ceil(g/2)+|D|. The first possible layer-two loss, δ=g+ceil(g/2), has |D|=1. For odd g each of the g reflections has one loop; that residue must be absent and one member of every transposed pair must be selected. For even g the only eligible reflections have h odd, since even h gives two loops and an extra loss. In either case reject h∈R_2, reject a required point on a loop or both members of a transposed pair required, and otherwise count 2^(floor(g/2)−e), where e is the number of pairs hit by R_1. With both generator heights >2 the number of words at that deficit **with a layer-two hole** is
```
g·2^((g−1)/2)                 g odd,
(g/2)·2^(g/2)                 g even.
```
This equality describes the displayed band when g≥2; for g=1 its first onset lies past δ<2g. Words with no layer-two hole add binom(g−|R_1|,δ−g+1). Example (n,k)=(15,6) at δ=5: four words have one layer-two hole; one has none.

At δ≤g+ceil(g/2)+1 within the band, only |D|≤2 is possible. For two holes the graph has maximum degree two after deleting looped vertices. The two reflections compose to the translation by the difference of their labels. Equivalently one can decompose the graph into paths and cycles and evaluate the marked independence polynomial by the two-state recurrence (exclude or include, latter requiring previous vertex excluded); a cycle conditions on its first state. With at most quadratic many choices of D, this gives a polynomial-time band extending the binomial formula. Marks are enforced locally in the recurrence. This is an additive-torsion obstruction at one phase of the cyclic integral model; it is not a claim about the released Lean quotient.

## Replay

Exhaustive primitive binary word enumeration agrees with the graph formula below 2g in all 120 density buckets through length 16. The toy replay enumerates independent sets directly; the path and cycle algorithm need not.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a, mod=(a,b)=>(a%b+b)%b;
function check(n,k) {
 const g=gcd(n,k),b=n/g,a=k/g;
 let x=0;while(mod(a*x-1,b))x++;
 let R=[[],[],[]];
 for(const [j,h] of [[1,a],[-1,b-a]])if(h<=2)R[h].push(mod((j-h*x)/b,g));
 let actual=new Array(2*g).fill(0), formula=actual.slice(), first=0;
 for(let mask=0;mask<(1<<n);mask++){
  let S=[0];
  for(let j=0;j<n;j++)S.push(S[j]+(mask>>j&1));
  if(S[n]!==k)continue;
  let d=0,ok=true;
  for(let j=1;j<n;j++){
   d+=Math.floor(k*j/n)-S[j];
   if(k*j===n*S[j] || S[j]>Math.floor(k*j/n)){ok=false;break;}
   for(let i=1;i<n;i++)if((i+j<=n?S[i+j]:S[i+j-n]+k)-S[i]<S[j]){ok=false;break;}
   if(!ok)break;
  }
  if(ok&&d<2*g)actual[d]++;
 }
 const vals=Array.from({length:g},(_,i)=>i);
 for(let dm=0;dm<(1<<g);dm++){
  const D=vals.filter(i=>dm>>i&1);
  if(R[2].some(i=>dm>>i&1))continue;
  for(let bm=0;bm<(1<<g);bm++){
   const B=vals.filter(i=>bm>>i&1),d=2*g-1+D.length-B.length;
   if(d>=2*g||R[1].some(i=>!(bm>>i&1)))continue;
   if(B.some(i=>B.some(j=>dm>>((i+j)%g)&1)))continue;
   formula[d]++;
   if(D.length&&d===g+Math.ceil(g/2))first++;
  }
 }
 for(let d=0;d<2*g;d++)if(actual[d]!==formula[d])throw Error([n,k,d,actual[d],formula[d]]);
 if(a>2&&b-a>2&&g>1) {
   let expected=(g%2?g:g/2)*2**Math.floor(g/2);
   if(first!==expected)throw Error([n,k,first,expected]);
 }
 return [actual,first];
}
let buckets=0;
for(let n=2;n<=16;n++)for(let k=1;k<n;k++){check(n,k);buckets++;}
console.log({buckets,example:check(15,6),secondExample:check(14,6)});
```
