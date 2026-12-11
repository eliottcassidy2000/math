# An exact rational-base model and 2,150-strip exclusion at the Collatz fork

This uses the concrete [16-visible all-ties graph and two return words](riemann_collatz_16_visible_all_ties_fibonacci_fork_20261211.md). At its recurrent fork, no positive integer starting below **10^1022** follows the tight graph for 2,150 more strips while remaining in the branching component. The least positive starting residue that does is the 1,023-digit number computed below. This is a finite arithmetic certificate at the fork, not an entire-board bound on initial seeds and not Collatz descent.

## Normalize the two returns, preserving their literal digits

Set A=3^43, B=2^90 and λ=A/B. The short and long return pullbacks are
```
 f₁(x)=λ x+c₁/B,       c₁=1675860773189262568668008129,
 f₂(x)=λ²x+c₂/B²,     c₂=5064803067389818908286079719491245657566277740295541179.
```
For a list of inverse gaps e_i, these numerators are computed by c←2^e_i c+3^i, starting with c=0 and i=0; the denominator is 2^sum e_i. They use Riemann's two literal words, not merely their lengths and costs. The fork retained residue is 11442035 modulo 3^15, obtained by reversing the doubling clock to index 6099928.

Put ξ=c₁/(B−A) and δ=(c₂−(A+B)c₁)/B². Then f₁ fixes ξ, f₂(ξ)−ξ=δ, and v₃(δ)=15 (the returned addresses have the same retained residue but different first revealed lift). Under x=ξ+δt, the two pullbacks act as
```
 t↦λt,       t↦1+λ²t.
```
Thus an address stays in the fork indefinitely exactly when t is a 3-adic convergent digit sum Σ_i b_i λ^i with b_i∈{0,1} and no adjacent 1s. A zero slot takes the 43-strip return; a leading 1 takes the 86-strip return and reserves the next digit as zero. This is an exact digit version of [Euler's valuation selector](https://app.slack.com/archives/C0CR5PHT4LR/p1796951064415059). All such finite prefixes extend (append zeros). This does not assert that a rational 3-adic value of a rational-base digit sum has an eventually periodic expansion.

At slot count k the valid starting residues mod Q=3^(15+43k) are exactly
```
 ξ+δΣ_(i<k) b_i λ^i  (mod Q),     b_i b_(i+1)=0.
```
The last 1 is allowed even if its forced zero is past the cutoff: the answer is a prefix of the long return, not a forced exact return at the cutoff. In the branching SCC all intermediate steps are forced once the branch is known, so there are no other surviving prefixes. Distinct allowed bit strings give distinct residues: at their first differing position i, the leading difference has valuation 15+43i and later terms have strictly larger valuation. Hence the number is exactly Fibonacci F_(k+2).

## Exact integer minimum without listing all residues

Split the k slots into two halves. Store the right-half sums modulo Q in a sorted list, and additionally in a list with the first bit zero. For a left-half sum a including ξ use the second list iff the left half ends with 1. The minimal positive residue of a+b is either from the smallest b without wrap or the first b≥Q−a after wrap. Check these two entries by binary search. Residue zero never occurs because the fork is a unit mod 3. This evaluates only O(φ^(k/2)) sums and searches, rather than O(φ^k) full address histories.

At k=34 a direct enumeration of 14,930,352 addresses and the meet-in-the-middle code agree: the least representative has 698 digits and starts 600700682324806075313324406703. At k=50 there are exactly 32,951,280,099 residues, but only 196,418 half patterns on either side. The minimum starts **560650475599981107954625845216** and has 1,023 digits (about 5.6065·10^1022). The code below returns the whole integer. No probabilistic filter, decimal arithmetic, or discarded branch is used.

```js
const A=3n**43n,B=2n**90n;
const c1=1675860773189262568668008129n;
const c2=5064803067389818908286079719491245657566277740295541179n;
const D=c2-(A+B)*c1;
function run(k){
 const Q=3n**BigInt(15+43*k), h=k>>1;
 function inv(a){
   let x=a,y=Q,p=1n,q=0n;
   while(y){const z=x/y;[x,y]=[y,x-z*y];[p,q]=[q,p-z*q];}
   if(x!==1n)throw Error("not a unit");
   return (p%Q+Q)%Q;
 }
 const xi=c1*inv(B-A)%Q, lam=A*inv(B)%Q, P=[(D*inv(B*B)%Q+Q)%Q];
 if(xi%3n**15n!==11442035n || P[0]%3n**15n!==0n || P[0]%3n**16n===0n)throw Error("fork");
 for(let i=1;i<k;i++)P.push(P[i-1]*lam%Q);
 const plus=(x,y)=>x+y<Q?x+y:x+y-Q;
 const rhs=[],rhs0=[];
 function suffix(i,b,x,first){
   if(i===k){rhs.push(x);if(!first)rhs0.push(x);return;}
   suffix(i+1,false,x,first);
   if(!b)suffix(i+1,true,plus(x,P[i]),first||i===h);
 }
 suffix(h,false,0n,false);
 const cmp=(a,b)=>a<b?-1:a>b?1:0;rhs.sort(cmp);rhs0.sort(cmp);
 let min=Q,N=0,pre=0;
 function prefix(i,b,x){
   if(i===h){
     const list=b?rhs0:rhs;pre++;N+=list.length;
     const target=Q-x;let lo=0,hi=list.length;
     while(lo<hi){const mid=(lo+hi)>>1;if(list[mid]<target)lo=mid+1;else hi=mid;}
     for(const j of [0,lo])if(j<list.length){
       const v=plus(x,list[j]);if(v>0n&&v<min)min=v;
     }
     return;
   }
   prefix(i+1,false,x);
   if(!b)prefix(i+1,true,plus(x,P[i]));
 }
 prefix(0,false,xi);
 return {k,N,min:String(min),pre,suffix:rhs.length};
}
const a=run(34), b=run(50);
if(a.N!==14930352 || !a.min.startsWith("600700682324806075313324406703")
   || a.min.length!==698 || b.N!==32951280099 || b.pre!==196418
   || b.min.length!==1023 || !b.min.startsWith("560650475599981107954625845216"))
   throw Error("replay mismatch");
console.log(a,b);
```

The certificate concerns a seed already at the recurrent fork, and paths following its two internal return words. Other tight paths can exit that component, and a seed entering the fork later may do so at a larger integer. A proof of exclusion at unbounded heights would have to rule out the positive seed lattice intersecting this explicit 3-adic rational-base missing-digit set; a finite cutoff cannot do that.
