# The fixed-endpoint graft: phase control for two reflection colors

This extends [Euler's odd pendant path](https://app.slack.com/archives/C0CR5PHT4LR/p1797036634098429) and [same-color two-socket graft](https://app.slack.com/archives/C0CR5PHT4LR/p1797036655960529) for Erdős #19. Separated paired slots have a phase constraint. A slot ending at a reflection fixed point reverses the constraint: an all-odd **even-length** pendant path can then use exactly its new vertices, with no extra addresses in the slot. Opposite-color two-socket grafts also have an explicit separated-slot construction. This is conditional endpoint-sum surgery, not a new unrestricted coloring theorem.

## Setup and phase rule

Keep the old labels and large-edge colors. An ordinary pair of labels x,y uses color x+y, in the ambient label group. A requested color C at x is harmless if C−x=x, if the mate is absent, or if the distinct mate shares some large edge with x. A socket is a private old label at which the intended color differs from the old incident color and whose distinct mate is already covered by the parent edge. For an attachment, use one old socket for a pendant, or two distinct sockets for a bridge. Keep old requests safe too: in particular do not fill a previously vacant mate address of an old request unless the new pair is covered. These conditions also apply between independently reserved slots. One can require every old request to be discharged internally as a stronger sufficient hypothesis.

Let k be the number of path edges, with sizes r_i≥3, b the number of old sockets (1 or 2), and q=1+Σ(r_i−1)−b the number of fresh vertices. Set c'=c+h with h nonzero. In the integer model take the first q distinct labels of

    a, c−a, a+h, c−a−h, a+2h, c−a−2h, …

so the consecutive sums alternate c,c'. Place the fresh labels in path order and carve them into edges of the prescribed sizes, minus one at each socket position, with one junction shared between consecutive pieces. Use color c on odd edges and c' on even edges. At a junction, the two orbit neighbors give the two requested mates; each neighboring pair is covered regardless of which of the two large edges supplies the request. An interior label has its requested mate among its two neighbors. No requirement is imposed on the parity of individual r_i.

At the first fresh label the inward sum is always c; at the last fresh label the inward sum is c for q even and c' for q odd. The final edge wants c for k odd and c' for k even. Thus the complete matching of phase types for this construction is:

| Terminal slot | k odd | k even |
|---|---|---|
| Last request discharged by the inward link | q even | q odd |
| Last request discharged by a fixed point of the other reflection | q odd | q even |

For the first row one can take two disjoint arithmetic blocks (one longer by a site when q is odd). For the second row impose **c=2a+(q−1)h**. The labels are exactly the centered progression {a,a+h,…,a+(q−1)h}, in its outside-in order. Its terminal label is fixed by c'=c+h if q is even, and by c if q is odd. This proves the second row rather than relying on a nonexistent partner in the far block. In a fully occupied board, a remote, unprotected outward mate is not a valid substitute. In a partial board it can be harmless if absent; the table classifies these two discharge mechanisms, not all possible charts.

Two useful instantiations:

* **Even all-odd pendant:** q is even. If the old c-socket comes with an available centered interval [a,a+q−1], c=2a+q−1, take h=1. The last fresh label is (c+1)/2 and requests c+1, so it creates no ordinary pair. Sizes (3,3), for example, use the fresh order a,a+3,a+1,a+2: edges {old,a,a+3} and {a+3,a+1,a+2}. Euler's separated odd-path rule covers the other parity without needing a center.
* **Opposite-color bridge:** k even, an even number of the r_i even, hence q odd. Take separated block lengths (q+1)/2,(q−1)/2 and borrow c and c+h at the two old sockets. For sizes (3,3) the fresh order is a,c−a,a+h; the shared label c−a already has both covered mates. The odd-length same-color bridge in Euler's note occupies the even-q entry of the same table.

The proof also works mod M whenever distinct labels remain distinct, the two colors are distinct, and the stated reservations and mate conditions hold. A vacant centered progression is a stronger hypothesis than an arbitrary paired slot; the proof neither moves arbitrary old labels nor promises that such a progression exists in any given no-slack core. In particular [Shannon's bipartite palette theorem](https://github.com/eliottcassidy2000/math/commit/59e5e19170ec45e7f1007aef43edd60ac2ca55f0) answers a different question: whether an n-coloring exists without preserving the endpoint-sum schedule.

## Dictionary and checks

The port bit here records **which** reflection supplies the terminal incidence; a count of links alone loses it. The exact algebraic carrier is the ordered pair of involutions s(x)=c−x, t(x)=c+h−x, with ts(x)=x+h. The fixed-point defect is different from an ordinary alternating link. This is an oriented, marked two-color carrier, not an A000568 count or an identification of the reflections with crystalline Frobenius. The three archive draws that suggested tests were:

* [Integer-seam Dirichlet baseline](https://github.com/eliottcassidy2000/math/commit/3558d72b4cdc7e00ebe77897d543f1a14f0a53df): check the exact boundary correction before declaring a lost site.
* [Marked Segre–Petersen pairing](https://github.com/eliottcassidy2000/math/commit/3045171b739768a3e9cd3fc0a458baf153bea0e6): retain the identity of the mate, not just its presence.
* [Direct scalar-twist transport costs](https://github.com/eliottcassidy2000/math/commit/761420e7470ee795f28c5fd52ec2223488615731): test the direct endpoint state instead of assuming individual jumps add.

The following JavaScript replay checks 43,680 cases: every ordered size word of length 1–6 with sizes 3–6, both socket counts, and four signed steps. It tests the fresh labels and every requested fresh mate; inherited socket and reservation conditions are hypotheses, not verified for a particular core by this replay.

```js
let checks=0;
function replay(r,b,c,h,a,fixed){
 const k=r.length,q=r.reduce((s,z)=>s+z-1,1-b);
 const seq=Array.from({length:q},(_,i)=> i%2===0?a+i/2*h:c-a-(i-1)/2*h);
 const right=k%2?c:c+h;
 if ((right===(q%2?c+h:c))===fixed) throw Error("phase");
 if (fixed&&2*seq.at(-1)!==right) throw Error("fixed endpoint");
 if (new Set(seq).size!==q) throw Error("aliases");
 const E=[]; let j=0;
 for(let i=0;i<k;i++){
   const left=i===0,end=i===k-1;
   const len=r[i]-Number(left)-Number(b===2&&end);
   E.push(seq.slice(j,j+len)); j+=len-1;
 }
 if(j!==q-1) throw Error("cut");
 for(let i=0;i<k;i++) for(const x of E[i]){
   const y=(i%2?c+h:c)-x;
   if(x!==y&&!E.slice(Math.max(0,i-1),i+2).some(B=>B.includes(x)&&B.includes(y))) throw Error("uncovered");
 }
 checks++;
}
function walk(r,k){
 if(r.length<k){for(let s=3;s<=6;s++)walk([...r,s],k);return;}
 for(const b of [1,2]) for(const h of [-5,-1,1,5]){
   const q=r.reduce((s,z)=>s+z-1,1-b);
   const rightIndex=1-k%2,inwardIndex=q%2;
   const fixed=rightIndex!==inwardIndex;
   if(fixed){const a=-13,c=2*a+(q-1)*h;replay(r,b,c,h,a,true);}
   else{const a=0,c=(2*q+5)*h;replay(r,b,c,h,a,false);}
 }
}
for(let k=1;k<=6;k++)walk([],k);
console.log(checks);
```
