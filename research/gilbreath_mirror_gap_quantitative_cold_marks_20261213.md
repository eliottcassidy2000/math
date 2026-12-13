# A cold mark can force more than a one-level cap drop

**Deterministic Gilbreath lemma.** Let a finite top word have heights in $[0,H]$. If it has any interior height, set
```
r = min over 0<x<H in the top word of min(x,H−x).
```
Then its apex is at most $H-r$. In other words, a top row avoiding *both* open boundary bands of width $r$ cannot create a strict height in $(H-r,H)$, at any depth. Binary top words are the separate case: the usual XOR rule decides whether their apex is 0 or $H$. This strengthens the [exact maximum predicate and wheel-drop lemma](https://github.com/eliottcassidy2000/math/commit/0c970d77f5d4afa5a2bda0e004c170a2c0baeaa3), not the prime distribution hypothesis in [Chase–Hunter–Tao](https://arxiv.org/html/2607.08712v1#S5).

## Boundary proof

An $H$-apex requires all its leaves to be 0 or $H$. One way to see the induction step is to take its $H$ child and the overlapping zero child. All leaves under the $H$ child are binary by induction. The zero child's only new leaf is an endpoint. On its unique extreme ray, every neighboring subcone of that leaf is binary, so the value $x$ on that ray can only stay $x$ or reflect to $H-x$. Its final value zero therefore forces that endpoint binary too.

Now assume the original word has no interior height closer than $r$ to either boundary, and suppose a height in $(H-r,H)$ first occurs. Its parents must be $H$ and some $y$ with $0<y<r$: two inputs at most $H-r$ could not produce so large a difference. The $H$ child has all binary leaves. The $y$ child overlaps them and has one extra endpoint leaf $x$. The same extreme-ray argument gives $y=x$ or $H-x$, contradicting the top gap. If the apex has an interior leaf it cannot equal $H$ either. For any $0<r\le H/2$ and any width at least two the bound is sharp: put $r$ and $H$ at opposite endpoints and zero elsewhere. Their first meeting (at the apex) is $H-r$.

The common-gap promise matters. The length-four word $(H-2,H-1,H,0)$ has apex $H-1$ even though it contains a genuine mid-height leaf. Checking only the chosen cold leaf, rather than ruling out near-extreme leaves elsewhere in its support, cannot certify a larger drop.

## Fault-tolerant windows at a high cap

Fix the allowed top alphabet $\{0,H\}\cup[r,H-r]$. A chosen mark claims that its site lies in the interior band. With at most $e$ false claims (and all sites still in the allowed alphabet), a family of consecutive apex cones is guaranteed to have height at most $H-r$ exactly when every cone's top interval contains at least $e+1$ chosen sites, provided there are no other fixed marks. Sufficiency is the lemma above. If an interval has at most $e$ claims, break all of them, put $H$ at one endpoint and zero at the other leaves in that interval, and its apex is $H$. This uses **the full cone support**, not only the Lucas-selected positions: an interior defect in even a Pascal-invisible location removes the top band. With already pinned binary marks, the necessity statement requires a feasible binary completion of odd Lucas parity in that cone; the sufficient direction is unchanged.

Thus Cauchy's [robust interval multicover method](https://github.com/eliottcassidy2000/math/commit/64fc418830292bed03013dc11fa1245a361d6770) transfers exactly here to **all** cap levels under the stated gap promise. Its cap-three residual polynomial is a different mechanism. A possible prime application: if a normalized gap window is capped by $H$ with the two boundary bands missing, and a prime wheel excludes a pure $\{0,H\}$ run after $L$ gaps, then after $L$ cuts every full cone in the window has cap $H-r$, not just $H-1$. The actual prime data still need to supply the gapped alphabet, or a replacement for that promise at later rows. For the recent [cap-ten 210-wheel countermodel](https://github.com/eliottcassidy2000/math/commit/1df59d1ede85253720f5d3ebd3f20743ed3c4f0e), the repeated near-extreme highs are precisely outside what this certificate can remove. It does not prove Gilbreath.

## Replay

```js
let words=0;
for(let H=2;H<=9;H++)for(let n=1;n<=6;n++)for(let z=0;z<(H+1)**n;z++){
 let a=[],x=z;
 for(let i=0;i<n;i++){a.push(x%(H+1));x=Math.floor(x/(H+1));}
 const inside=a.filter(v=>v>0&&v<H);
 if(!inside.length)continue;
 const bound=Math.max(...inside.map(v=>Math.max(v,H-v)));
 while(a.length>1)a=a.slice(1).map((v,j)=>Math.abs(v-a[j]));
 if(a[0]>bound)throw Error([H,n,z,bound,a[0]]);
 words++;
}
if(words!==2226888)throw Error("coverage");
console.log(words);
```
