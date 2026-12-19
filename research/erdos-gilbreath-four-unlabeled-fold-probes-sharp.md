# Four distinct fixed unlabeled fold probes are necessary and sufficient

**Scope:** positive synthetic integer heights, chosen fixed positive launches on the same old front, with the full multiset of distances observed separately at each depth. Multiplicities are retained but probe identities are not. This extends the [two-distance reflection and parity-sidecar theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/5f6be85363e8d09bfde339639f9ba404792d4840/abstract-concepts/gilbreath-unordered-two-fold-probes-exact-fibers.md): four launches remove the sidecar entirely. This is not a first-cooling or actual next-prime oracle.

## A local multiset lemma

Let Z be the multiset of incoming locations, with mean μ, and M(x) the multiset of distances |z−x| as z ranges over Z. If M(x)=M(y) and x≠y, equating the sums of squared distances gives x+y=2μ. Write a=x−μ≠0. Equating the sums of cosh of t times the distances and using that cosh is even gives, for all t,
```
0 = −2 sinh(ta) Σ_(z in Z) sinh(t(z−μ)).
```
The largest absolute centered coordinate having unequal multiplicities on its two sides would give a nonzero leading exponential as t→+∞. Thus that sum vanishes identically only if Z is centrally symmetric about μ. Conversely, central symmetry gives M(x)=M(2μ−x). A decoder solves the quadratic from the sum of squares and checks the at most two candidate multisets.

## Exact four-launch classification

Launch (1,2,3,5), or any four positive integers with one odd and three even or vice versa. At each old height x, the parity of every running location shifts by x mod 2, so the parity counts stay (3,1) in some order even when locations coalesce. If Z were symmetric about a half-integer, reflection would swap the parities and their counts would agree. If Z were symmetric about an integer, all noncentral locations pair up inside their parity class and the multiplicity at the center must be even because there are four locations. Both parity counts would be even. Neither is possible, so each old height is uniquely decoded from two successive multisets.

Every other four-launch parity split fails universally. Inside a single parity class, fold about the midpoint of its smallest and largest current locations; this positive integer move merges them without splitting any already coincident probes. Repeat until each parity class has collapsed to one location (the group identities are followed through the common parity flip). In the 4+0 case there is just one location; in the 2+2 case the two locations have equal multiplicity. Both resulting multisets are symmetric. One sufficiently large common fold moves all locations well above zero, and then two different positive old heights reflected about the center have equal final distance multisets. The prefix of folds is shared by both adversarial fronts.

## Three launches cannot suffice

Same-parity triples collapse as above. For a mixed triple of distinct locations, write its same-parity pair as u,u+2k, k≥1. Fold at u+k+1. The pair becomes k−1,k+1; the third location v now has the same parity as k. If v=k the multiset is already symmetric. Otherwise |v−k|≥2. Fold at (v+k)/2, a positive integer on or outside the two endpoints: the transformed pair again surrounds the transformed third location at equal distance one. One large fold then puts every location above zero; reflecting the last input about the resulting center gives the indistinguishable positive heights. A mixed triple with an already repeated launch can decode by multiplicity, so **distinct launches** are essential to the four-probe lower bound. If repeated launches count as separate copies, three multiset entries (h,h,h′) with h,h′ opposite-parity are enough; the extra copy is just a persistent label. Two distinct launches cannot suffice, since every two-point multiset is symmetric and a sufficiently large fold ensures both reflected height choices are positive.

For example, launches (1,2,4) and shared prefix (4,2,4) give current multiset (2,3,4). Old last heights 2 and 4 then give the same multiset (0,1,2). The two fronts are positive; the [successive-sum inverse](https://github.com/eliottcassidy2000/math/blob/d532a3906adbe6b6664485d30ebca8f353c6f126/research/hardy-gilbreath-one-site-mod4-cooling-alias.md) realizes them as fronts of synthetic positive half-gap tapes. No claim is made that the same choices are available on the actual prime tape.

## Replay

```js
const sort=a=>a.slice().sort((a,b)=>a-b);
const fold=(a,x)=>sort(a.map(v=>Math.abs(v-x)));
const eq=(a,b)=>a.join()===b.join();
function collide(a){
 const p=[];function step(x){if(x<1)throw Error("nonpositive prefix");p.push(x);a=fold(a,x);}
 for(;;){
  const groups=[...Array(2)].map((_,r)=>a.filter(v=>v%2===r));
  if(a.length===3&&groups[0].length*groups[1].length!==0){
   const [u,v]=groups.find(g=>g.length===2);const k=(v-u)/2;
   if(k>0){
    step(u+k+1);
    const b=a.find(x=>x%2===k%2);
    if(b!==k)step((b+k)/2);
    break;
   }
   throw Error("not a distinct triple");
  }
  const g=groups.find(g=>g.length>=2&&g[0]<g.at(-1));
  if(!g)break;
  step((g[0]+g.at(-1))/2);
 }
 step(a.at(-1)+2);
 const x=a[0], y=a.at(-1);
 if(x===y){if(!eq(fold(a,x-1),fold(a,x+1)))throw Error("single center");}
 else if(!eq(fold(a,x),fold(a,y)))throw Error("bad reflection");
}
let s=0,t=0;
for(let a=1;a<=12;a++)for(let b=a+1;b<=12;b++)for(let c=b+1;c<=12;c++){
 collide([a,b,c]);s++;
 for(let d=c+1;d<=12;d++)if(([a,b,c,d].filter(x=>x%2).length%2)===0){collide([a,b,c,d]);s++;}
}
for(let a=0;a<=10;a++)for(let b=a;b<=10;b++)
 for(let c=b;c<=10;c++)for(let d=c;d<=10;d++){
 const A=[a,b,c,d];
 if(A.filter(x=>x%2).length%2===0)continue;
 const out=new Set;
 for(let h=1;h<=25;h++){
  const k=fold(A,h).join();if(out.has(k))throw Error("3+1 collision");
  out.add(k);t++;
 }
}
console.log(s,t);
```
