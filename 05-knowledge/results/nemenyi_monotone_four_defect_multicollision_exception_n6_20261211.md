# Four-defect rank dominance for general monotone slices, with a six-symbol exception

Start from the full \(n\)-cycle. Apply four nonbijective monotone maps of cyclic degree one, with independent uniform rotations between them. Multiple collisions within a map are allowed. For \(n=5\) and every \(n\ge7\), the adjacent single-collision edit stochastically maximizes the resulting image rank. At \(n=6\) it still maximizes the upper tails at ranks 5 and 4, but **fails** at rank 3: the map \((0,0,2,2,4,4)\) used every time has rank exactly 3 with probability one, whereas the adjacent edit's rank is at least 3 with probability \(208/216=26/27\).

This extends [the four-defect single-collision theorem](https://github.com/eliottcassidy2000/math/blob/1cca43c3fb2c029a052e6603a293da171bfa4c4a/05-knowledge/results/nemenyi_monotone_four_defect_rank_dominance_20261211.md) and [the arbitrary monotone three-update comparison](https://github.com/eliottcassidy2000/math/commit/5060143f6a346d6aa6d0ceaca59cf89d6682f1a2). It concerns the first four defects, not later tails. Conditional comparisons also apply to banks mixed with rotations, at a fixed sequence of defect positions.

## Reduce the first and last maps

A first defect can be replaced by a single adjacent edit whose one missing point is also missing from the original image. The new image contains the old one and remains a superset under every subsequent common map. For the last defect, choose a neighboring pair in one nontrivial fiber and replace the map by a single collision on that pair. The rank of any input set cannot decrease under the replacement: if both elements of that pair are present the original map already merges them, and otherwise the replacement is injective on the set. Any cyclic monotone nonbijection has such a pair. Uniform rotations make the precise mark of either single edit irrelevant to the comparison; rotate marks as needed. It is therefore enough to fix one single first and last edit and consider arbitrary second and third defects.

In what follows a \(k\)-hole set has rank \(n-k\). A defect preserves that rank on at most \(2k\) incoming rotations, since a fixed collision pair must meet the holes. A single edit after a one-hole input preserves one hole on exactly two rotations, and produces \(n-2\) two-hole outputs, once each with hole pair \(\{d,z\}\), \(z\notin\{0,d\}\), where \(d\) is the missing point and the duplicate is 0. All counts use \(n^3\) rotation choices.

## Two upper tails, every \(n\ge5\)

If a middle map has full-input deficiency (number of holes) at least 2, the final one-hole tail is zero. To get final rank at least \(n-2\), a middle map of deficiency at least 3 makes success impossible. A deficiency-2 map has either one triple fiber or two double fibers, so at most four inputs in nonsingleton fibers.

- If the second map has deficiency 2, the input has one hole. There are at most four rotations for that hole to land in a nonsingleton fiber, giving two holes; all others give three. Each remaining map must preserve the two-hole rank, giving at most \(4^3=64\) successful triples.
- If the third map has deficiency 2 and the second is single, the two one-hole outputs of the second map give at most \(2\cdot4\cdot4\) successes. Its \(n-2\) two-hole outputs give at most \(16(n-2)\) successes, by the same rank-preservation bound.

Both bounds are strictly smaller than the adjacent count \(28(n-2)-2\) for \(n\ge5\). If both middle maps are single the comparison is the earlier theorem.

## Rank at least \(n-3\), for \(n\ge7\)

The adjacent failure count (at least four holes) is \((n-4)^3\). Here are lower bounds on failures when a middle map has deficiency greater than 1.

**Second map has deficiency at least 2.** From three holes, at least a fraction \(1-(6/n)^2\) fail after the remaining two maps; from two holes, at least \((n-4)(n-6)/n^2\) fail. A deficiency-2 second map leaves at least \(n-4\) out of \(n\) rotations with three holes; maximize the remainder at two holes for a lower bound. The total failure count is at least
\[
(n-4)(n^2-36)+4(n-4)(n-6),
\]
which exceeds \((n-4)^3\) by \((n-4)(12n-76)>0\). If its deficiency is at least 3 instead, all \(n\) rotations give at least three holes and the bound is \(n(n^2-36)\), also strictly above the adjacent count.

**Second map is single; third has deficiency 2.** Keep only the \(n-2\) two-hole outputs of the second map. When rotated into the third map, an unordered pair of input holes has two assignments to the two starting holes, except that an oriented difference \(d\) (with matching assignment) is forbidden. Let \(t\in\{3,4\}\) be the number of nonsingleton inputs of the third map and \(s=n-t\) the number of singleton inputs. Both holes singleton force four holes at once, and there are at least \(s(s-1)-s=s(s-2)\) assignments of that kind, since there is at most one forbidden outgoing assignment per singleton. Exactly one singleton forces at least three holes; there are at least \(2st-2t=2t(s-1)\) such assignments, since each nonsingleton participates in at most one forbidden difference of each orientation. This gives at least
\[
 n s(s-2)+2t(s-1)(n-6)
\]
failures. Subtract the adjacent count: the excess is \(10n^2-93n+208\) at \(t=3\), and \(10n^2-112n+304\) at \(t=4\). Both are positive at \(n=7\) and increasing thereafter.

**Second map is single; third has deficiency at least 3.** Deficiency at least 4 gives certain failure. At deficiency exactly 3 there are at most six nonsingleton inputs. Among the \(n(n-2)\) assignments of pairs from the two-hole outputs, at most \(6\cdot5=30\) miss every singleton input. The others create at least four holes; the exceptional assignments create at least three. This yields at least \(n^2(n-2)-180\) failures, again strictly above the adjacent count for \(n\ge7\).

Together these are all rank tails; the adjacent rank is always at least \(n-4\).

## The six-symbol obstruction and the small-cycle census

On six symbols the map that sends each adjacent pair onto one even symbol preserves the set \(\{0,2,4\}\) under any shifted input of that form: each pair receives one element. The first application creates that evenly spaced triple, so repetitions keep rank 3. Even with the first and last maps single, the same middle pair of maps attains rank exactly 3: one initial hole does not empty any double fiber, and a final single adjacent edit cannot collide two members of a rotated evenly spaced triple.

The replay enumerates nonnegative cyclic step vectors summing to \(n\), with output origin fixed (other output origins do not change the experiment). After the first/last reduction it checks all middle pairs for \(n=5,6\). The maximum tail counts for ranks \(n-1,n-2,n-3\) are [8,82,124] at \(n=5\) and [8,110,216] at \(n=6\), over \(125\) and \(216\) rotations. These are 15,625 and 212,521 pairs, respectively.

~~~js
function verify(n){
 const V=(1<<n)-1;
 const pop=x=>{let z=0;for(;x;x&=x-1)z++;return z};
 const rot=(x,s)=>((x<<s)|(x>>(n-s)))&V;
 const adj=Array.from({length:n},(_,i)=>i===1?0:i);
 const maps=[];
 function rec(left,A){
  if(A.length===n-1){const f=[0];let t=0;for(const h of A){t+=h;f.push(t%n);}if(new Set(f).size<n)maps.push(f);return;}
  for(let j=0;j<=left;j++)rec(left-j,[...A,j]);
 }
 rec(n,[]);
 function im(f,H){let G=0;for(let i=0;i<n;i++)if(H>>i&1)G|=1<<f[i];return G;}
 const l=Array.from({length:V+1},(_,H)=>Array.from({length:n},(_,s)=>pop(im(adj,rot(H,s)))));
 const P=maps.map(f=>Array.from({length:n},(_,s)=>im(f,V^(1<<s))));
 const Q=maps.map(f=>Array.from({length:V+1},(_,H)=>{
  let L=[0,0,0];for(let s=0;s<n;s++)for(const r of l[im(f,rot(H,s))]){
   for(let j=1;j<=3;j++)L[j-1]+=Number(r>=n-j);
  }return L;
 }));
 let lim=[8,28*(n-2)-2,n**3-(n-4)**3],max=[0,0,0],best=[];
 for(const [i,p] of P.entries())for(const [k,q] of Q.entries()){
  const c=[0,0,0];for(const H of p)for(let j=0;j<3;j++)c[j]+=q[H][j];
  for(let j=0;j<3;j++){if(c[j]>max[j]){max[j]=c[j];best[j]=[maps[i],maps[k]];}}
 }
 return [n,P.length,P.length*Q.length,max,best];
}
console.log([5,6].map(verify));
~~~
