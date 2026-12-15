# Multi-append integer endpoint counts for erased terminal faces

[Hadamard's first-hot face enumerator](https://github.com/eliottcassidy2000/each-problem/blob/e6818b6e433b27a212c4cf1416307479322ca150/gilbreath/hot-first-append-erased-terminal-face-weight-enumerator.md) counts the possible starting suffixes by weight. After the first append, the weight is no longer sufficient. But the independent block flips can be retained only while they can still influence future columns. This computes the exact **joint** distribution of integer endpoints for every subsequent append, not just marginal parity or an interval enclosure.

Take the supplied width L=2^k, a compatible baseline initial binary suffix x, terminal erasures indexed by the face A∪S, S⊆B, with A,B disjoint sets of address bits, and known incoming *integers* c₁,…,c_T. By Pascal inversion the free choices independently flip blocks G_S={S∪U: U⊆A}. The retained terminal reports only need to be correct modulo two; parity obeys prefix XOR even across heat.

## Column scan

Store Y(j)=(y₁(j),…,y_T(j)) at one depth. Initialize Y(0)=(c₁,…,c_T). If the actual initial bit at column j is b, then

    Y(j+1) = (|Y₁(j)−b|, |Y₂(j)−Y₁(j)|, …, |Y_T(j)−Y_(T−1)(j)|).

Read the right-hand side from the **old** column. Branch once on each block flip at its first position, keep the choice only until its last position, and merge equal states consisting of Y and the still-live flip assignments, adding multiplicities. After the L original columns, output Y₁(L); advance once using b=0 and output Y₂(L+1); continue to Y_T(L+T−1). The added zeros just extend the diagram beyond the old boundary: no fictitious cell enters the causal cone of a valid endpoint, since an endpoint in row t uses a driver only up to the endpoint of row t−1. Thus the scan computes the full joint law over all affine completions.

## Exactly when the address geometry is cheap

If A is nonempty, let h be its highest bit and let q be the number of bits of B below h. The peak number of live block assignments is exactly 2^q, in the sense of number of blocks whose flip has been opened and not yet closed. All blocks with the same higher-B bits fit within the same interval of length 2^(h+1). Within that interval exactly 2^q block spans all cross its midpoint: their first positions are S and their last positions are S∪A. Intervals belonging to different higher-B bits are disjoint. If A is empty, no flip needs storing after its single cell. In particular when A is a set of low bits and B lies entirely above it, the scan stores at most one block flip, even with exponentially many affine suffixes.

Let H=max(1,c₁,…,c_T). All integer states stay in [0,H], since the absolute difference of two values in that interval stays in it. With w the peak number of open block choices, at most (H+1)^T 2^w states are needed per column, plus O(T) work per state (ignoring the bit lengths of counts and masks). This is a fixed-duration exact integer certification algorithm, not a claim that actual future carries are known from parity.

## Same weight, different answer, even on an aligned face

Use width eight, A={bit 0, bit 1}, B={bit 2}, all-zero baseline and incoming carries (2,6). The four allowed suffixes and their actual first and second endpoints are:

    00000000 -> (2,0)
    11110000 -> (0,2)
    00001111 -> (0,0)
    11111111 -> (0,0).

The middle two both weigh four and cool on the first append, but the second sees different integer histories. Counting by weight or keeping each endpoint's parity cannot distinguish them. The column transfer keeps the missing order information in T integer slots rather than carrying every whole suffix completion forward.

## Replay

Compare against exhaustive completion on 1,300 generated charts, skipping the largest all-free cube.

~~~js

function count(x,A,B,C){
 const L=x.length,T=C.length,groups=[];
 for(let j=0;j<L;j++)if((j&~B)===0)groups.push(j);
 const id=new Map(groups.map((g,i)=>[g,i]));
 // Mask weights are BigInt to support wider erasure sets in the general implementation.
 let dp=new Map([[C.join(",")+"|0",1n]]),max=1;
 const step=(y,b)=>y.map((v,i)=>Math.abs(v-(i?y[i-1]:b)));
 for(let j=0;j<L;j++){
   const next=new Map(), s=j&B, active=!(j&~(A|B)), bit=active?1n<<BigInt(id.get(s)):0n;
   for(let [key,w] of dp){
     let [v,z]=key.split("|"), y=v.split(",").map(Number), q=BigInt(z);
     for(const flip of active&&j===s?[0,1]:[+(active&&!!(q&bit))]){
       let qq=flip?q|bit:q;if(active&&j===(s|A))qq &= ~bit;
       let k=step(y,x[j]^flip).join(",")+"|"+qq;
       next.set(k,(next.get(k)||0n)+w);
     }
   }
   dp=next; max=Math.max(max,dp.size);
 }
 const E=new Map();
 for(let [key,w] of dp){let y=key.split("|")[0].split(",").map(Number),z=[];
  for(let t=0;t<T;t++){z.push(y[t]); y=step(y,0);}
  const k=z.join(",");E.set(k,(E.get(k)||0n)+w);
 }
 return [E,max];
}
function brute(x,A,B,C){
 const G=[];for(let s=0;s<x.length;s++)if(!(s&~B))G.push(s);
 let out=new Map();
 for(let b=0;b<2**G.length;b++){
   let z=x.map((v,j)=>v^(j&~(A|B)?0:(b>>G.indexOf(j&B))&1)),E=[];
   for(let c of C){let y=[c];for(const v of z)y.push(Math.abs(y.at(-1)-v));z=y;E.push(z.at(-1));}
   let k=E.join(",");out.set(k,(out.get(k)||0n)+1n);
 }return out;
}
let u=4, rand=n=>((u=(Math.imul(u,1664525)+1013904223)>>>0)%n);
for(let k=0;k<1300;k++){
 const L=[1,2,4,8,16][rand(5)],A=rand(L),B=rand(L)&~A;
 if(B===15)continue;
 const x=Array.from({length:L},()=>rand(11)&1),C=Array.from({length:1+rand(5)},()=>rand(12));
 const [a]=count(x,A,B,C),b=brute(x,A,B,C);
 if(a.size!==b.size||[...a].some(([k,v])=>b.get(k)!==v))throw Error([L,A,B,C]);
}

~~~

This combines the atlas's [two-boundary carry distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/1a1b51a52ad370574e8705386062e029b10d3af0/abstract-concepts/gilbreath-two-boundary-trace-pascal-and-integral-carry.md), [guarded ternary address](https://github.com/eliottcassidy2000/math/commit/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6) for deleting only dead address choices, and the [exact sparse hot carry](https://github.com/eliottcassidy2000/math/blob/af0a14aa7d5ef6316e729ca4262e681e9822be26/research/gilbreath-exact-sparse-hot-carry-transport.md) state theorem. It still does not predict the integer carry word or prove Gilbreath.
