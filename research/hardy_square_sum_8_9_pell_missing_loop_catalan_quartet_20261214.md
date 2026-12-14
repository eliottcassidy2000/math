# Why 8 and 9 are opposite ports in the square-sum graph

Write Q_n for the loopless square-sum graph on 1,…,n. This extends the [September square-sum audit](https://github.com/eliottcassidy2000/math/blob/a42f62d6d218b4e8bcbeba28f9c3ad6a2b7e9a50/05-knowledge/results/collatz_mod6_20260922_w6_square_sum_hamiltonicity.md) and the [Catalan quartet card](https://github.com/eliottcassidy2000/abstract-structures/blob/f3025059bad0ca6b1e3e9b1d59c2d12dc44eb438/abstract-concepts/catalan-cross-ratio-twin-sandwich.md).

## The exact missing contact and the Pell family

The virtual neighbors of x are its reflections y=square−x. At 9, the square 9 would give the forbidden vertex 0, and the squares 16,25 give real neighbors 7,16. Shift x down one to 8: its neighbor candidates shift up one, to 1,8,17. The 9-shell now creates 1, but the 16-shell becomes a self-loop and vanishes. Thus 8 has real neighbors 1,17,…, while 9 has 7,16,… . In particular these are the two leaves of Q₁₅; 9 gets repaired at 16 and 8 only at 17.

For t≥2, let N(x) denote the infinite positive, loopless neighborhood. The exact set identity is
`N(t²−1) = ({1} ∪ (1+N(t²))) \ {t²−1}`.
There is no self-loop to remove from N(t²), since 2t² is not a square. The deleted item on the right is actually present exactly when 2(t²−1) is a square, i.e. **t²−2u²=1**. The Pell solutions come from powers of 3+2√2; the square-predecessor vertices begin 8, 288, 9800, with square partners 9, 289, 9801. These are missing-loop analogues, not assertions about their endpoint degrees. Only t=3 has the deletion in the immediately next square shell: 2(t²−1)=(t+1)² rearranges to (t−3)(t+1)=0. At arrival in Q_(t²−1), t≥4 already has both 1 and 2t+2 as neighbors, since t²−1≥2t+2 and neither is a self-loop. That is why the early delay at 8 is exceptional even inside the Pell family.

## Topology at the first complete chain

Q₁₄ is a tree with leaves 8,9,10. Adding 15 joins 1 and 10, creating the only cycle, 1–3–6–10–15–1, with tails attached at 1 and 3. A spanning path must take both tails, and so must traverse the long arc between their attachment vertices. Equivalently it deletes exactly the shortcut 1–3. This proves uniqueness up to reversal without searching for paths:
`8–1–15–10–6–3–13–12–4–5–11–14–2–7–9`.
The famously small contact 4–5 is mandatory, whereas 1–3 is omitted. The next two graphs merely extend the two ends by 9–16 and 8–17. The vertex 18 attaches to 7 and restores the three-leaf obstruction. This is about spanning paths, not a loss of connectivity.

## What survives the Catalan-quartet translation?

For m odd, the marked twin-pair edges on {m−4,m−2,m+2,m+4} have sums 2m−6 and 2m+6. At m=5 these are 4 and 16. This is the **only** positive odd center with both edges: two positive even squares differing by 12 give (b−a)(b+a)=12 for positive even roots a,b, hence (a,b)=(2,4). The other four possible sums are 2m (twice) and 2m±2. The equal opposite sums 2m are never square because m odd; for a genuine all-prime quartet at regular center m≡15 mod30, 2m±2 are nonsquares modulo 5. Hence every regular prime quartet has **at most one** square-sum edge and the 105 quartet has none. A regular twin-pair edge occurs exactly when its midpoint is 2k²; it must then have 3|k. For the left pair, k≡±1 mod5, and for the right pair k≡±2 mod5. These are exact address conditions, not guarantees of primality.

Up to flank bound 10⁶ there are 166 prime quartets. Four have one square-sum edge: m=9 (the exceptional cross edge 5–11), m=15 (17–19), m=34845 (34847–34849), and m=734475 (734471–734473). No quartet has two. The prime translation keeps the marked projective cross-ratio and the Rule 90 offset stencil, but can change the graph even from two disjoint contacts to none. In contrast, scaling all labels by an integer square d² gives an exact induced copy of Q_n on {d²,2d²,…,nd²} (not on a whole initial interval). This separates geometric rescaling of the square graph from translation of the prime quartet.

```js
const sq=x=>Number.isInteger(Math.sqrt(x));
const adj=(x,y)=>x!==y&&sq(x+y);
for(let t=2;t<=150;t++){
 const a=t*t-1,b=t*t;
 for(let y=1;y<=250;y++)
  if(adj(a,y)!==(y!==a&&(y===1||adj(b,y-1))))throw Error("port "+[t,y]);
}
const n=17,v=[8,1,15,10,6,3,13,12,4,5,11,14,2,7,9];
for(let i=1;i<v.length;i++)if(!adj(v[i],v[i-1]))throw Error("chain");
const tails=[];
for(let m=14;m<=18;m++){
 const leaves=[];
 for(let x=1;x<=m;x++){
  let d=0;for(let y=1;y<=m;y++)d+=Number(adj(x,y));
  if(d===1)leaves.push(x);
 }
 tails.push(leaves.join());
}
if(tails.join(";")!=="8,9,10;8,9;8,16;16,17;16,17,18")throw Error("leaves");
const L=1e6,p=new Uint8Array(L).fill(1);p[0]=p[1]=0;
for(let a=2;a*a<L;a++)if(p[a])for(let b=a*a;b<L;b+=a)p[b]=0;
let total=0,found=[];
for(let m=5;m+4<L;m+=2){
 let a=[m-4,m-2,m+2,m+4];if(!a.every(x=>p[x]))continue;total++;
 let e=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)e+=Number(adj(a[i],a[j]));
 if(e>1)throw Error("too many edges");if(e)found.push(m);
}
if(total!==166||found.join()!=="9,15,34845,734475")throw Error("quartets");
console.log({total,found,tails});
```
