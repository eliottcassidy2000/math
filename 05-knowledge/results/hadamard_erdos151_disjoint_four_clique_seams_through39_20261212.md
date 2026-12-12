# Erdős #151 through 39 by disjoint four-clique seams

This closes the order-36 step in the [matching-seam proof through 35](https://github.com/eliottcassidy2000/math/commit/eea8b2ff168762aed5ab702a9f730eff285485e8). It is an independent derivation of the range in [Veljjanoski's earlier public claim](https://github.com/veljjanoski/erdos151), not a new size record or a complete proof of the open problem.

A counterexample on 36 vertices would require safe size nine, so Δ≤8. The [maximum-degree-eight K4-free theorem](https://github.com/eliottcassidy2000/math/commit/063a14d1ac4f43609c0f79e9a22db356cd7bb3da) rules out the K4-free case. Clique sizes five through eight are excluded by the omitted-clique-vertex reserve: their reservoirs have sizes at least 15,15,17,21, enough at earlier proved orders. A maximum clique of size at least nine or a complete graph is immediate from the basic reserve arguments.

Thus the putative counterexample has clique number four. For every four-clique C, the external neighbor sets of its corners each have size at most five. Any three must have union at least 15: otherwise the other 32 vertices include at least 18 anticomplete to the three retained corners, supplying a safe six-set by the smaller-order result. It follows that all four external neighbor sets have size five and they are pairwise disjoint.

## The marked butterfly cannot occur

For a corner v of C, suppose its outside link has two distinct triangles. With only five vertices they intersect. Each triangle together with v gives another four-clique. The two new four-cliques intersect in at least two vertices. Choose a vertex of the second outside the first. It joins at least two corners of the first, contradicting the disjoint external neighbor sets proved for **every** four-clique.

Each outside link therefore contains at most one triangle. Such a five-point link is unmarked: any edge coloring with no monochromatic triangle extends over one new vertex adjacent to the five points. In fact the triangle, if present, is an isolated component, as noted in [Kaczynski's correction](https://github.com/eliottcassidy2000/math/commit/8930631b830c11e0d39fe1dd2cabcb5ebae22372): a fourth link vertex touching any point of that triangle would see two corners of the newly formed K4 (the original corner and that point). A triangle-free link on at most five vertices is unmarked by Bikov's four-clique-free marked-link bound for triangle-free links; an isolated triangle is likewise unmarked, and coloring disconnected parts independently extends the star. The self-contained exact replay below still verifies the weaker sufficient restriction of at most one triangle. No claim about the complete list of arbitrary marked links is used.

## Delete and reinsert

Delete four-cliques until the induced remainder is K4-free. It has maximum degree at most eight so take its triangle-free-in-both-colors edge coloring. When reinserting a four-clique, color its four outside stars independently using the unmarked-link fact (it also applies to a smaller outside link by padding isolated points). No outside vertex sees two corners, so there is no triangle with exactly two clique vertices. Color the K4 itself, e.g. one matching red and its complementary 4-cycle blue. All properties persist on induced restriction so this can be iterated. The resulting coloring produces a safe nine-set, contradiction. [Angeltveit's Ramsey bound and Exoo's lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v32i4p30) give R(3,10)≥40; apply the order-36 result by induced restriction up to order 39.

## Exact five-point check

Each potential edge has one of three states: absent, color 1, color 2. For each admissible configuration with at most one triangle, try the 32 spoke colorings; a spoke pair is forbidden only when it repeats the old edge's color. This proves the finite lemma independently of any classification figure.

```js
let checked=0;
const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);
for(let z=0;z<3**10;z++){
 const A=Array.from({length:5},()=>Array(5).fill(0));let q=z;
 for(const [i,j] of E){A[i][j]=A[j][i]=q%3;q=Math.floor(q/3);}
 let nt=0,ok=true;
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let k=j+1;k<5;k++){
   const [a,b,c]=[A[i][j],A[i][k],A[j][k]];
   if(a&&b&&c){nt++;if(a===b&&b===c)ok=false;}
 }
 if(!ok||nt>1)continue;
 let hit=false;
 for(let bits=0;bits<32;bits++){
   if(E.every(([i,j])=>!(A[i][j]===1+((bits>>i)&1)&&
                         A[i][j]===1+((bits>>j)&1)))){hit=true;break;}
 }
 if(!hit)throw Error("unextendible link");
 checked++;
}
console.log(checked);
```

At the next Ramsey jump, the contact counts no longer force the four exterior links to be disjoint. The genuine new issue is simultaneous repair of multiple exterior marks, not a single missing color.
