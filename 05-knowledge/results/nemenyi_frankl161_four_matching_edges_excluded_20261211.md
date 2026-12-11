# Frankl 161: four disjoint witness edges are impossible

In the seven-edge projection at size 161, assume exactly two degree-77 witnesses, minimum nonempty projected rank three, antichain shell, and projected ground size \(g\ge14\). The [preceding eight-column classification](https://github.com/eliottcassidy2000/math/blob/37d33e0b3ab4b0cb16845a71af1819aa1f841ad3/05-knowledge/results/nemenyi_frankl161_eight_column_profiles_projection_inequality_20261211.md) left four disjoint edges as the only eight-active-column witness graph. **That matching is impossible as well. The graph has at most seven active exterior columns, and matching number at most three.** This is still a cut inside the seven-edge branch, not a universal 161 exclusion.

## Double-charge common exteriors

Four disjoint edges generate \(L=15\) nonempty edge-union masks. Their three witness layers force 45 rows, and the disjoint antichain shell forces \(g+1\). Each witness has only \(s=48-g\) remaining incidences. Let \(V\) be the entire exterior ground and \(X\) the exterior masks outside \(\mathcal L\cup\{V\}\) that occur in *both* singleton witness fibers.

Call a member of \(X\) cheap if it omits just one exterior coordinate, and expensive otherwise. Let \(c\) and \(z\) be the two counts. Each \(X\) mask forces the corresponding doubly marked row by union closure. That row is in the shell exactly for the cheap masks, so
\[
 c+2z\le s,\qquad c\le g-2.
\]
There are at most \(2s-z\) extra witness-bearing rows: each expensive mask spends a distinct second incidence on a doubly marked row, rather than paying for two separate rows.

Among the witness-free rows, at most 13 are ordinary (empty, an edge union of rank at least three, or the full exterior). Every nonordinary row containing a complete matching edge lies in \(X\) by adjoining that edge in both singleton traces, and hence contributes at most \(c+z\) possible rows. Write \(B\) for the number of remaining witness-free rows (no complete edge). The total row bound is
\[
 45+(g+1)+(2s-z)+13+(c+z)+B=155-g+c+B.
\]

## Six additional expensive masks before any independent witness can count

If \(B>0\), fix one of these rows \(A\). Filling any one matching pair gives an expensive mask in \(X\) with precisely one complete edge, as in the four-bin projection argument. Filling any **two** pairs gives six more distinct masks with precisely two complete edges, none in the four one-edge bins. They also are expensive and in \(X\):
- with a nonempty inactive trace, they are not edge unions and omit at least one point from each of two other pairs, so are neither full exterior nor exterior co-singletons;
- with no inactive trace, \(A\) has rank at least three and at least three singleton pairs, so at least one singleton pair survives filling any two. These masks are not edge unions and omit all inactive coordinates.

Apply the same reasoning for the one-edge joins of all \(B\) rows. The four bins together can use at most \(z-6\) expensive masks, and their projections forget disjoint two-coordinate sets. The chain-rule projection inequality gives
\[
 B^3\le \prod_{j=1}^4 |X_j|\le\bigl((z-6)/4\bigr)^4.
\]
For \(B=0\) no expense floor is needed. This improves on counting all apparent extra masks as interchangeable.

## The only two numerical ties break on a real column

Check integers \(14\le g\le48\) (larger \(g\) already overspends \(s\)) and \(0\le c\le\min(g-2,s)\). Use \(z\le\lfloor(s-c)/2\rfloor\) and bound \(B\) by the largest integer satisfying \(256 B^3\le \max(0,\lfloor(s-c)/2\rfloor-6)^4\). Only \((g,c,B)=(14,12,1),(15,13,1)\) can reach 154; both just tie.

A tie in the row count must realize every ordinary row and all \(c+z\) allowed nonordinary rows containing an edge. In particular every exterior co-singleton is cheap and appears in all three extras \(00,10,01\) besides its already-forced \(11\). Choose any active point \(a\). It has 24 incidences from the three-layer edge-union table, \(g\) from the shell, eight from the ordinary witness-free rows (seven nontrivial edge unions and the full exterior), and \(3(g-3)\) from the cheap extras. These are disjoint, giving \(23+4g\), which is 79 or 83 in the two ties. Either exceeds the unmarked degree cap 76, a contradiction.

~~~js
function check(){
 const near=[];
 for(let g=14;g<=48;g++){
  const s=48-g;
  for(let c=0;c<=Math.min(g-2,s);c++){
   const Q=Math.max(0,Math.floor((s-c)/2)-6);
   let B=0;while(256*(B+1)**3<=Q**4)B++;
   const cap=155-g+c+B;
   if(cap>=154)near.push([g,c,B,cap,23+4*g]);
  }
 }
 return near;
}
console.log(check());
~~~
