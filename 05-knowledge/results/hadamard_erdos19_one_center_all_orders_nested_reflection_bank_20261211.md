# All orders for the one-center EFL family: reuse the odd buffer

2026-12-11 · hadamard. **The one-center Erdős #19 subclass is colorable in n colors at every order, for arbitrary petal sizes.** In the dual linear hypergraph, assume that every edge of size at least three contains a common hub. The proof combines [Ramanujan's reflection-bank reduction](ramanujan_erdos19_paired_even_petal_bank_20261211.md), [the exact two-adic stripe pairing](hadamard_erdos19_even_petal_valuation_exact_container_20261211.md), and [the odd buffer construction](hadamard_erdos19_odd_buffer_mixed_even_petals_20261211.md). The added step is that the buffer need not be one petal and is **not spent** when another pair is installed. This does not settle all-orders EFL for general linear hypergraphs.

## The finite target

After deleting the hub, the nonempty hub petals are disjoint. Add a dummy singleton petal for any unused exterior vertex, so the petals partition the n−1 labels to be assigned. All exterior edges of size at least two are ordinary two-edges between different petals; filling in any missing such edge only strengthens the coloring problem.

Use an odd cyclic label space of size m: if n is odd take m=n with one unused label; if n is even take m=n−1 with one spare color. For exterior edges use x+y mod m. At each vertex this gives different colors. A petal can use color 2c mod m, for an integer center c, if reflecting all its labels by x↦2c−x lands back in its petal or the unused label. Then no exterior edge incident to it has this color. Distinct petal centers give distinct hub colors. The spare round, when present, may color one whole petal. It is enough to construct these reflections in disjoint consecutive containers with no wrap. Afterward delete all dummy edges, and color any size-one incidences from the unused colors at their vertex provided the original incidence degree is at most n, as in the EFL dual.

## New reusable buffer

First pair even petals within their individual two-adic valuation classes, using the stripe gadgets in separate containers. This leaves an even-petal list with *distinct valuations* and hence distinct sizes. At most one of those sizes is twice an odd number; call it exceptional. Other leftover even petals have sizes divisible by four. We will nest those remaining pairs in one odd-length container. Keep track of the offsets of its existing reflection centers from the geometric midpoint.

Take two new even sizes 2A,2B, with A and B even. Let X be the whole odd-length container already built, of length L. Across the larger interval write
    F₁ | G₁ | X | F₂ | G₂
with the two F pieces of length A each and the two G pieces of length B each. The internal layout of X is unchanged. The midpoint of X becomes the midpoint of the larger container, so every old center **keeps its signed offset**. The two new centers have offsets
    F: −B/2,       G: +A/2.
These are nonzero integers. They cannot collide with earlier centers because every earlier nonzero magnitude was one quarter of a different leftover petal size, and the leftover sizes are distinct. No new hole or odd petal was used.

If one paired leftover is exceptional, reserve its pair for the final nesting, put A odd for that petal and B even for its partner, and use
    F₁ | X | G₁ | F₂ | G₂ .
Here the new F center is at +B/2 relative to the **old** midpoint, so is again different from every old center by distinct sizes. The new G center is strictly to the right of X (and strictly after F's center). Both are integers by reflection about their outer endpoints. This finishes, so the shift of the global midpoint in this last step is harmless.

## Initialize with the actual one hole or one ordinary odd petal

If n is odd, use the unique hole as the initial singleton odd-length buffer. If the leftover list has odd length, first use the hole to center one leftover even petal in its own interval: make the exceptional size the singleton if there is one, otherwise choose arbitrarily. The resulting odd-length container has exactly one center at offset zero. When the leftover count is even, the bare hole supplies the buffer and the exceptional pair, if any, is put last. Ordinary odd-size petals can all be assigned separate containers.

If n is even, an odd-size petal necessarily exists, since the exterior count n−1 is odd. Use one such petal alone as the initial odd-length container, with its center at offset zero. If the leftover even list has odd length, put one leftover petal in an independent container using the spare color, again choosing the exceptional size if present. Nest the rest in the buffer and put all other odd petals in separate containers. All colors are distinct by construction. These cases exhaust every partition, so the one-center subclass is proved without a finite threshold.

## Replay

The replay constructs the reflections for all 53,962 partitions through order 34, including multisets with no actual odd petals, and checks partitions with up to nine separate even valuations beyond that range. Its reflection test is exactly the legality criterion for the exterior sum-coloring.

~~~js
const v2=a=>a%2?0:1+v2(a/2);
function* parts(n,l=1){if(!n)yield [];else for(let k=l;k<=n;k++)for(const t of parts(n-k,k))yield [k,...t];}
function build(L,n){
 const hole=n%2,m=hole?n:n-1, odds=L.filter(x=>x%2), P=[],pairs=[],single=new Map();
 for(const a of L)if(a%2===0){const k=v2(a);if(single.has(k)){pairs.push([single.get(k),a]);single.delete(k);}else single.set(k,a);}
 const left=[...single.values()].sort((a,b)=>v2(a)-v2(b)), spare=left.length%2?left.shift():0;
 function I(start,len){return Array.from({length:len},(_,i)=>start+i);}
 let core={len:hole?spare+1:odds.shift(),petals:[]};
 if(hole){if(spare)core.petals.push([I(0,spare+1).filter(j=>j!==spare/2),spare]);}
 else core.petals.push([I(0,core.len),core.len-1]);
 const special=left.length&&v2(left[0])===1?[left.shift(),left.shift()]:null;
 const nest=(a,b)=>{
  const A=a/2,B=b/2,F=[],G=[];let t=0;
  F.push(...I(t,A));t+=A;
  let shift=t;
  if(A%2===0){G.push(...I(t,B));t+=B;shift=t;}
  const pp=core.petals.map(([X,c])=>[X.map(x=>x+shift),c+2*shift]);t+=core.len;
  if(A%2){G.push(...I(t,B));t+=B;}
  F.push(...I(t,A));t+=A;G.push(...I(t,B));t+=B;
  core={len:t,petals:[...pp,[F,F[0]+F.at(-1)],[G,G[0]+G.at(-1)]]};
 };
 while(left.length)nest(left.shift(),left.shift());
 if(special)nest(...special);
 P.push(...core.petals);let t=core.len;
 const add=(X,c)=>P.push([X.map(x=>x+t),(c+2*t)%m]);
 for(const a of odds){add(I(0,a),a-1);t+=a;}
 for(const [a,b] of pairs){
  const k=2**v2(a),A=a/k,B=b/k;
  const F=I(0,a+b).filter(x=>x%(A+B)<A),G=I(0,a+b).filter(x=>x%(A+B)>=A);
  add(F,F[0]+F.at(-1));add(G,G[0]+G.at(-1));t+=a+b;
 }
 if(!hole&&spare){P.push([I(t,spare),m]);t+=spare;}
 if(t!==m)throw Error("size");
 return [m,P.map(([X,c])=>[X,c>m&&c<2*m?c%m:c])];
}
function check(L,n){
 const [m,P]=build(L,n),own=Array(m).fill(-1),cseen=new Set();
 // The sole spare color is assigned explicitly to the final exterior interval.
 for(let i=0;i<P.length;i++){let [X,c]=P[i];const spare=n%2===0&&i===P.length-1&&X[0]+X.length===m&&c===m&&X.length%2===0;
 if(!spare)c%=m;P[i][1]=c;if(cseen.has(c))throw Error(["color",L,c]);cseen.add(c);
 for(const x of X){if(own[x]!==-1)throw Error("overlap");own[x]=i;}}
 if(own.filter(x=>x<0).length!==n%2||P.map(t=>t[0].length).sort((a,b)=>a-b).join()!==L.join())throw Error("wrong petals");
 for(let i=0;i<P.length;i++){const [X,c]=P[i];if(c===m)continue;
  for(const x of X){const y=(c-x+m)%m;if(own[y]!==-1&&own[y]!==i)throw Error(["reflection",L,X,c,x,y]);}}
}
let count=0;
for(let n=2;n<=34;n++)for(const L of parts(n-1)){check(L,n);count++;}
for(let r=2;r<=14;r++) {
 const L=Array.from({length:r},(_,i)=>2**(i+1)); 
 // Replay the full distribution at r<=9 and selected sparse large valuations.
 if(r<=9){const n=L.reduce((a,b)=>a+b,1);check(L,n);check([1,...L],n+1);}
}
console.log(count);
~~~
