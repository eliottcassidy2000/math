# Exact retirement in a full two-root page switch

The [insertion-only two-root rule](https://github.com/eliottcassidy2000/math/commit/75e70be60dc5a2b72671eab2b989d8fd9b36ed41) keeps the old witness arms fixed and cannot use candidates with three or more old pages. In the following same-order menu, those candidates *are* installed: selected arms may be retired, and the switch explicitly covers their orphaned old edges. The [cleared two-root panels](https://github.com/eliottcassidy2000/each-problem/commit/5de1c70eca4f86bb848b0793ec07c7e4f2a7e193) supply the corresponding marked shape. Neither proves such a panel gains in every extremizer.

Let u,v be nonadjacent roots of a one-page graph, and select a set C of common neighbors. For x∈C, write b_x for the partner of x in the matching induced by N(u), and a_x for the partner in N(v). All named tips on either side are distinct and independent, and the two sides are disjoint. Indeed, a partner of x at one root cannot neighbor the other root: that would give the edge x–partner two pages.

The *full switch* inserts u–a_x and v–b_x for every x∈C. It may delete original arms u–b_x and v–a_x, and may not change any other edges. In the result keep one or two triangles on every edge. Let Q be the named tip contact graph between A={a_x} and B={b_x}. The original a_x–b_x is never present because it would add a page to an edge through x.

## Exact minimum deletion ledger

Call the neighbors of a_x in N(u) other than x and the named B its fixed extra witnesses, and define those of b_x symmetrically. Deleting named arms removes only the corresponding named extra witnesses, not the fixed ones.

1. **Feasibility test.** If a candidate has at least two fixed extra witnesses, the full switch is impossible; so is a fixed witness shared by two candidates from the same root. Otherwise deleting **all** named arms works, with zero net gain. Mark a candidate blocked if it already has one fixed extra witness.
2. **Eligibility of a retained arm.** The arm v–a_x can be retained only if a_x has Q-degree at most one; if it has a unique Q-neighbor b_y, the candidate v–b_y must be unblocked. Symmetrically for u–b_x. A degree-zero arm is always eligible.
3. **Exact optimum.** Keep every degree-zero arm. For each vertex of Q of degree at least two, keep one arm from its eligible degree-one neighbors, if any. For each isolated single-edge component of Q, keep one eligible arm if any. No other arms can be kept. The number kept is exactly the maximum **net gain**, and subtracting it from 2|C| gives the minimum number of deletions in this menu.

When there are no fixed extras, the count is the number of isolated vertices, plus one per isolated edge, plus one per vertex of degree at least two having at least one leaf. In particular a nonempty minimum-degree-two contact graph makes the full switch exactly cost-neutral even though every named spoke is installed. If there is a weight for keeping an arm, take the largest positive weight in its class instead; the conflict classes do not interact.

## Proof

The primary triangle for u–a_x is u,x,a_x, and for v–b_x it is v,x,b_x. Deleting u–b_x retires only its old triangle u,x,b_x, whose other edges u–x and x–b_x are both already covered by the two new primary triangles. The same holds on the other side. Conversely, if an old arm is retained, neither of its two other primary old edges ever receives more than one additional page. There cannot be a triangle with two inserted edges, since the two insertion stars have disjoint vertex sets and the leaf sets are independent.

Thus a new spoke gets one primary page and at most one extra; the old root-to-witness edge for that extra is the associated retained arm (or is fixed). A retained arm is charged once by every opposite Q-neighbor, explaining eligibility, and a blocked candidate prohibits any further such charge. With all named arms deleted, fixed witnesses cause no other conflict: a cross edge in a fixed extra page has one fixed endpoint, so only one of the two insertion stars can use it.

For eligible arms there are just two remaining conflicts. Two retained arms on one side cannot share a Q-neighbor, since its candidate would gain two extras. A retained arm at each endpoint of a Q-edge cannot coexist, since their two extra pages would charge that same old cross edge. The first conflicts partition eligible leaves adjacent to a high-degree center into independent choice classes (at most one per class). The second can occur only on an isolated Q-edge because both eligible endpoints have degree one. In such a class one can keep any eligible arm. Degrees zero have no conflicts. This proves the formula, including arbitrary fixed witnesses. In the unblocked closed case the count follows from the decomposition into isolated vertices, isolated edges and high-degree centers supporting leaves, not from any matching of the named root pairs.

## Independent finite replay for the closed panels

Give each chosen off-diagonal Q-edge its own private third vertex for its old page. The replay compares the formula with direct validation of all full switches for every off-diagonal contact graph on 2, 3 or 4 labels per side (4,164 panels). At four labels, 108 contact graphs have zero gain.

```js
let comparisons=0;const out=[];
for(let k=2;k<=4;k++){
 const U=0,V=1,C=i=>2+i,A=i=>2+k+i,B=i=>2+2*k+i;
 const pairs=[];for(let i=0;i<k;i++)for(let j=0;j<k;j++)if(i!==j)pairs.push([i,j]);
 const id=(x,y)=>x<y?[x,y]:[y,x];
 const pc=Array.from({length:256},(_,x)=>x.toString(2).replaceAll("0","").length);
 const pop=x=>pc[x&255]+pc[x>>>8&255]+pc[x>>>16&255]+pc[x>>>24];
 let peaks=Array(2*k+1).fill(0);
 for(let cm=0;cm<1<<pairs.length;cm++){
  let n=2+3*k;const E=[],L=Array.from({length:2*k},()=>[]);
  const tri=(a,b,c)=>{E.push(id(a,b),id(a,c),id(b,c));};
  for(let i=0;i<k;i++){E.push(id(U,C(i)),id(V,C(i)),id(A(i),C(i)),id(B(i),C(i)),id(U,A(i)),id(V,B(i)));}
  for(let i=0;i<pairs.length;i++)if(cm>>i&1){const [x,y]=pairs[i];L[x].push(k+y);L[k+y].push(x);tri(A(x),B(y),n++);}
  let pred=0;
  for(let z=0;z<2*k;z++)if(!L[z].length)pred++;
  else if(L[z].length===1){const q=L[z][0];if(L[q].length===1&&z<q)pred++;}
  else if(L[z].some(q=>L[q].length===1))pred++;
  let got=-1;
  for(let mask=0;mask<1<<(2*k);mask++){
   let b=pc[mask];if(b<=got)continue;const N=Array(n).fill(0),F=E.slice();
   for(let i=0;i<k;i++){if(mask>>i&1)F.push(id(V,A(i)));if(mask>>(k+i)&1)F.push(id(U,B(i)));}
   for(const [x,y] of F){N[x]|=1<<y;N[y]|=1<<x;}
   if(F.every(([x,y])=>{const t=pop(N[x]&N[y]);return 1<=t&&t<=2;}))got=b;
  }
  if(pred!==got)throw [k,cm,pred,got];peaks[got]++;comparisons++;
 }
 out.push([k,peaks]);
}
if(comparisons!==4164||out[2][1][0]!==108)throw Error("wrong replay");
```

The high-codegree obstacle is therefore not just making a named spoke legal. Full swapping repairs orphaned pages for free, but to gain edges in dense leafless contacts one needs a partial or different switch, or a way to co-retire edges beyond the root arms.
