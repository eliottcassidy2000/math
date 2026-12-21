# Eight binary rails and no ternary rail from an identical fan birth

The [persistent three-port fan](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/session197/shared-three-port-fan/PROOF.md) has a one-step 3H+4 move. [The exact repeat](https://github.com/eliottcassidy2000/math/blob/fa37bbbc50c7166e9d676aecc473c4cc33b17030/research/chan-pak-marked-repeat-digit-and-carry-fan.md) showed why its 2-mode prevents that literal word from being a ternary digit. Here is the full same-birth classification on that old five-vertex core: eight nonconstant contact masks have an exact binary affine recurrence after the first step; no mask gives a ternary or higher affine recurrence even with an arbitrary nonempty tournament in the outer gap.

## Model and answer

The core has outmasks [26,16,3,6,12], marked at a=2. The newborns form a reverse-creation transitive chain, all with the same contact mask B of old core vertices that beat them. Let X_j be the core with j newborns. Outside it, use any nonempty tournament Z and a vertex b, with X_j→Z→b and X_j→b except b→a. Put g=H(Z), d=D(Z), where D is the ordered two-path-cover count allowing empties, and q=d/g. Then the full count is g times
```
h_j + q r_j
```
where h_j=H(X_j) and r_j is the ordered two-cover count on X_j with the first slot optionally empty and the second starting at a. Indeed, without b→a a path uses a whole-core path and a whole-gap path; with it the two slots across X_j have count r_j and the gap pieces form an independent D(Z)-cover. Rédei gives g odd; swapping the ordered slots without a fixed cover on a nonempty board gives d even; the two empty-slot choices give d≥2g. Thus q≥2 is an even numerator over an odd denominator in lowest terms.

Here are all nonconstant affine rails. For j≥1, h_j+q r_j=A·2^j+C as tabulated, so the physical recurrence is H_(j+1)=2H_j−gC.
```
B      A            C
 1     9+12q        5+6q
 2     21+23q       −5−3q
 4,5   12+24q       1−6q
 8     13+21q       3+q
16     15+20q       −1+q
27     15+15q       −1+3q
31     18q          13
```
For masks 4,5,31 this already holds from j=0. Mask 0 leaves the count unchanged by adding a source; mask 31 just extends the outer chain in the chain case (or prefixes Z by a transitive chain in general). Of the exact nontrivial binary rails, masks **1,2,16** need only one of the previously exposed vertices [0,1,4]. For instance with a one-vertex outer gap and mask 1, the full counts are 49,83,149,281,…: from 83 on the exact rule is 2H−17. These are physical repeated births, not a two-digit radix grammar; different masks may change the marked response when alternated.

## Exhaustiveness and physical parity obstruction

Delete the newborns from the one path or the two marked path slots of a cover. For a fixed core order and set of k occupied gaps, the newborns can be distributed in exactly k! S(j,k) ways (a surjection onto the k named occupied gaps). Each within-gap order is forced by the newborn chain. Two adjacent gaps of a single slot cannot both be occupied, since their shared core vertex would have to both beat and lose to the newborns. Thus for h the degree in the occupied-gap basis is at most 3, and for r it is at most 4: the first old slot has l+1 possible gaps, and the root-starting old slot has 5−l, giving at most ceil((l+1)/2)+ceil((5−l)/2)≤4 occupied gaps. The first slot may have zero old vertices. Consequently the five integer samples j=0,…,4 recover the all-order formula, by the triangular surjection basis and its nonzero diagonal j!. Equivalently the formula is a sum of distinct exponential modes 0,1,2,3,4. The 0-mode vanishes from j≥1.

An affine recurrence H_(j+1)=lambda H_j+c with H_j nonconstant must have just one nonzero mode of base >1: independence follows by a Vandermonde system after substituting the expression into the recurrence. The largest base is as follows:
```
1:  0
2:  1,2,4,5,8,16,27,31
3:  3,6,7,9,10,11,12,13,15,17,18,19,20,21,23,24,25,26,29,30
4:  14,22,28
```
For every base-4 mask the mode of base 3 stays positive. For base-3 masks the mode of base 2 stays positive on q≥2, except for three candidate cancellations: masks 6,12,20 have respectively 9−3q, 13−5q, 9−6q. The first two demand q=3 or 13/5, with odd numerator. The last demands q=3/2, smaller than 2. None can come from a physical outer tournament. In particular allowing such a module genuinely enlarges the formal parameter set but still cannot supply the missing homogeneous ternary carry cancellation.

## Independent subset-DP certificate

The certificate reconstructs the coefficients without enumerating the occupied gaps. h counts all full paths; r independently sums H(U) times the a-start count on its complement.
```js
function rails(W){
const n=5+W.length,L=1<<n,A=[26,16,3,6,12,...Array(W.length).fill(0)];
for(let j=5;j<n;j++)for(let i=0;i<j;i++)if(i<5&&(W[j-5]>>i&1))A[i]|=1<<j;else A[j]|=1<<i;
const all=new Float64Array(n*L),root=all.slice(),h=new Float64Array(L),s=h.slice();
for(let i=0;i<n;i++)all[(1<<i)*n+i]=1;root[4*n+2]=1;h[0]=1;
for(let x=1;x<L;x++)for(let z=x;z;z&=z-1){let i=31-Math.clz32(z&-z),v=all[x*n+i],w=root[x*n+i];h[x]+=v;s[x]+=w;
if(v||w)for(let y=A[i]&~x;y;y&=y-1){const j=31-Math.clz32(y&-y),k=(x|(1<<j))*n+j;all[k]+=v;root[k]+=w}}
let R=0;for(let x=0;x<L;x++)R+=h[x]*s[(L-1)^x];
return [h[L-1],R]}
function onto(j,k){
 if(k===0)return +(j===0);
 if(j===0)return 0;return k*(onto(j-1,k)+onto(j-1,k-1));
}
function choose(n,k){let b=1;for(let i=1;i<=k;i++)b=b*(n+1-i)/i;return b;}
const classes=[[],[],[],[],[]], table={};
for(let mask=0;mask<32;mask++){
 const ans=[[],[]];
 for(let j=0;j<=4;j++){const v=rails(Array(j).fill(mask));
  for(let a=0;a<2;a++)ans[a].push((v[a]-ans[a].reduce((t,c,k)=>t+c*onto(j,k),0))/onto(j,j));
 }
 const [H,R]=ans.map(B=>B.map((_,l)=>B.slice(l).reduce((t,c,k)=>t+c*choose(l+k,k)*(-1)**k,0)));
 const n=Math.max(H.findLastIndex(x=>x),R.findLastIndex(x=>x));
 if(H[n]<0||R[n]<0)throw Error("leading sign");
 classes[n].push(mask);
 if(n>=3){
  const [a,b]=[H[n-1],R[n-1]];
  if(a+2*b<=0||b<0)table[mask]=[a,b];
 }
}
if(JSON.stringify(classes)!==JSON.stringify([[],[0],[1,2,4,5,8,16,27,31],[3,6,7,9,10,11,12,13,15,17,18,19,20,21,23,24,25,26,29,30],[14,22,28]]))throw Error(JSON.stringify(classes));
if(JSON.stringify(table)!=='{"6":[9,-3],"12":[13,-5],"20":[9,-6]}')throw Error(JSON.stringify(table));

```
