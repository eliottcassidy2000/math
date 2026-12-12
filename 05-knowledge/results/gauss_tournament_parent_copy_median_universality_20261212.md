# Every finite median graph is an exact tournament parent-copy graph

2026-12-12. [Shannon’s distinct-role dependency construction](https://github.com/eliottcassidy2000/math/commit/4377f4679d28b917c9fd7af7e099bc5e41b8c943) and [Kaczynski’s median theorem](https://github.com/eliottcassidy2000/math/commit/bfd5de60c36de2195de66b58a7e42aece72f4973) show that the component-move graph of the modeled parent copies is median. The converse is exact: **every finite median graph with h hyperplanes is the single-vertex replacement graph of all copies of one parent inside an ordinary tournament with h extra vertices**. No ambient automorphism identifies two of those copies. Moreover h is the minimum extra count within the distinct-role model, even allowing simultaneous-component moves. The statement is about copies inside one fixed upper tournament, not the number of globally distinct upper tournaments or all unmarked intermediate classes.

## The finite local compiler

Embed a finite median graph M isometrically into the cube of its h hyperplanes, using the standard [isometric cube/Theta-class representation](https://arxiv.org/abs/1907.10398). Complement coordinates relative to one vertex so that the image S contains the empty word. Its graph is exactly the induced cube graph on S. Isometry and the common-interval median property imply S is closed under coordinatewise ternary majority: the three intervals fix those coordinates where two inputs agree.

A majority-closed set of words is determined by its projections onto at most two coordinates. Indeed, suppose all one- and two-bit restrictions of x occur in S. For any target set I of at least three coordinates, inductively find three words agreeing with x on I minus one coordinate, dropping a different coordinate for each word. Their majority agrees with x on all of I. Induct up to the full coordinate set. In the present embedding each coordinate varies, so the two-coordinate table alone suffices when h≥2. Since 00 occurs in every pair, each excluded combination is exactly an implication (10 or 01) or a conflict (11). This supplies the precise local entries, not merely a fit to a graph motif.

Take a parent T on n vertices with rigid and mutually nonisomorphic deletion cards at each depth d≤2h−1 (include depth zero for convenience). Select any h distinct roles v_i. Add x_i having the old role’s contact with every vertex outside the selected roles. For each i,j, fix the remaining three cross contacts to agree with the old arc precisely for the allowed bit pairs from S. Within-role arcs are arbitrary. All S states then occur; a two-bit exclusion rejects every other state.

To show these are *all* parent copies, let O be the old vertices omitted by any copy. Distinctness and rigidity of depth-|O| cards imply that its isomorphism from T fixes all retained old vertices: the source preimage of the retained old vertices must be the same deletion card, followed by its identity automorphism. If x_i were used for a role v_j different from v_i, its known agreement with v_i and its new agreement with v_j would make v_i and v_j have identical contacts outside the union of the chosen roles and O. Keeping only one of v_i,v_j in that union makes two distinct isomorphic deletion cards of depth at most 2h−1, a contradiction. Thus there is exactly one original-or-extra choice per role and no unmodeled copy.

Each bit can move individually in some valid edge, since it is a genuine nonconstant coordinate of a connected graph. Accordingly the move graph uses ordinary single-vertex replacements. Conversely, any distinct-role realization with k added vertices embeds its component graph isometrically into a cube of dimension at most k, by Shannon’s Hamming-distance formula. The h hyperplanes of M require at least h such coordinates. This proves the minimum.

Finally the frozen outside vertices are exactly the intersection of all copies, since every coordinate is nonconstant. An automorphism of the upper tournament fixes them pointwise by rigidity of the depth-h card (for h≥1). Each role pair is identifiable by its contacts to that fixed set: if two roles matched there, the two depth-(h−1) cards retaining just one role with the frozen set would be isomorphic. Hence all role pairs are setwise fixed. A pair cannot be swapped in an ordinary tournament because its internal arc would reverse. Thus the upper tournament is rigid. The case h=0 is the singleton using any rigid parent; h=1 uses the same proof without pair constraints.

## The card hypothesis is genuinely available

Let D=2h−1≥1. Choose a random labeled tournament on n vertices. Fix a depth d≤D, a domain card of m=n−d vertices, and an injection f from this domain into the full vertex set moving exactly r≥1 vertices. If f is an isomorphism to its image, then its action on unordered pairs imposes equality or opposite-sign constraints on at least
```
M >= binom(m,2) − binom(m−r,2) − r/2 >= r(m−2)/2
```
distinct nonloop pair comparisons. Only pairs of fixed vertices or exchanged pairs can remain fixed as unordered pairs. On independent edge variables the nonloop constraints form paths and cycles: the partial map is injective on unordered pairs. Each path contributes its full number of constraints, and a cycle of length at least two contributes at least half (an inconsistent sign cycle gives probability zero). So the probability for this fixed map is at most 2^[−r(m−2)/4]. There are at most n^(d+2r) choices of the domain, moved subset and moved images. Summing gives the failure bound
```
sum_{d=0}^D n^d sum_{r>=1} [n² · 2^(−(n−d−2)/4)]^r.
```
For example if n≥D+2 and (n−D−2)/4 ≥ (D+4)log₂ n, this is at most (D+1)/(n²(1−n^(−D−2)))<1. In particular for each h all sufficiently large n have a single parent capable of realizing every h-hyperplane finite median graph. For fixed h the random-parent success probability tends to one. This counts actual tournaments with the required deletion-card property, not independent assumptions on unrelated local cards.

## Exact local replay

Exhaust all subsets of each cube through dimension four containing the origin; for every majority-closed family verify exact recovery from its unary and binary projections. Report also how many such families are connected.
```js
function test(d){
 const q=1<<d;let closed=0,connected=0,checks=0;
 for(let k=1;k<(1<<q);k+=2){
  const X=Array.from({length:q},(_,i)=>i).filter(x=>k>>x&1);
  let good=true;
  loop:for(let i=0;i<X.length;i++)for(let j=i+1;j<X.length;j++)for(let l=j+1;l<X.length;l++){
   const [a,b,c]=[X[i],X[j],X[l]];if(!(k>>((a&b)|(b&c)|(a&c))&1)){good=false;break loop;}
  }
  if(!good)continue;closed++;
  for(let x=0;x<q;x++){
   let pass=true;
   for(let i=0;i<d;i++)for(let j=i;j<d;j++){const m=(1<<i)|(1<<j);pass&&=X.some(y=>(x&m)===(y&m));}
   if(pass!==Boolean(k>>x&1))throw Error([d,k,x]);checks++;
  }
  let seen=1,list=[0];
  for(let t=0;t<list.length;t++)for(let i=0;i<d;i++){const y=list[t]^(1<<i);if((k>>y&1)&&!(seen>>y&1)){seen|=1<<y;list.push(y);}}
  if(seen===k)connected++;
 }
 return [closed,connected,checks];
}
const results=[1,2,3,4].map(test);
if(results.map(x=>x.join()).join(';')!=='2,2,4;8,7,32;73,57,584;1442,1109,23072')throw Error("census");
console.log(results);
```
