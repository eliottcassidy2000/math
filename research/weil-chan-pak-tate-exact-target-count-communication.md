# A Tate-inspired communication lower bound for split tournament counts

The motivation is the communication-budget analogy in [§1.3 of the proposed Tate divisor proof](https://github.com/openai/math/blob/main/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex#L291-L319): turn a hypothetical arithmetic obstruction into rank savings and amplify them before applying a communication lower bound. This note gives a different, elementary model: an ordinary classical protocol for a tournament count. Its rank bound is not a verification or substitute for the manuscript's linear exchange model. It extends [Hadamard's mod-4 tournament seam](https://github.com/eliottcassidy2000/math/blob/6bcd6482e25b35c196461a2182d36812d5cae2fe/research/hadamard-tournament-seam-mod4-communication.md) to arbitrary overlap readouts, with exact budgets for every individual count.

## A family with few counts and expensive answers

Use n ordered blocks of three vertices. In a block fix c→a. Alice independently chooses the a,b orientation, and Bob the b,c orientation; write x_i,y_i=1 for a→b,b→c respectively. The triple is cyclic if and only if both bits are 1. A cyclic triple has three directed Hamilton paths, a transitive triple one. Put all cross-block arcs forward. A Hamilton path must visit the blocks in order and can concatenate any local paths. Hence the exact count is H(x,y)=3^|x∩y|, with just n+1 possible outputs. This is a Chan–Pak-style count gadget, not a construction attaining general prime values.

The same underlying tournament family has two sharply different costs. If players own entire blocks, a single bit transmits Alice's local count residue mod 4 and ceil(log2(n_A+1)) bits suffice for Bob to recover the whole count, where n_A is the number of Alice's blocks. If the players split the two varying arcs *inside each block*, exact H mod 4 costs n bits even with interaction. Exact H then also costs n: Alice can send x verbatim.

## The distinction imposed by two-party inputs

A deterministic transcript has a rectangle A×B as its set of possible (x,y). If Bob alone outputs, the output at that transcript may depend on y, but is constant in x for each such y. Its contribution to the answer matrix is an outer product, even in that model. Thus c bits imply answer-matrix rank at most 2^c.

For any real-valued readout g of the overlap size, the answer matrix factors as Z D Z^T. Z(x,S)=[S⊆x] is unit triangular in inclusion order; D(S,S)=Δ^|S|g(0), by binomial inversion. Its rank is the sum of binom(n,k) over the nonzero finite differences. For the residue-4 sign readout, (-1)^k, this gives full rank, recovering the exact n-bit result; [the mod-4 note](https://github.com/eliottcassidy2000/math/blob/6bcd6482e25b35c196461a2182d36812d5cae2fe/research/hadamard-tournament-seam-mod4-communication.md) also gives the bounded-error bound.

## Exact deterministic bits for spotting one prescribed count

Let 1<=j<=n. To test H=3^j take g(k)=[k=j]. The finite differences are zero for k<j and (-1)^(k-j) binom(k,j) otherwise. Put R_j=sum_(k=j)^n binom(n,k), the resulting rank. **The exact deterministic cost, even with interaction and only Bob required to output, is ceil(log2(1+R_j)).**

For the extra +1 above rank, take the input x=∅. Every leaf that it reaches has an all-zero output vector on that leaf's possible Bob inputs, so at least one leaf contributes zero rank. The rank R_j thus needs R_j other leaves. For the upper bound, Alice sends one of R_j+1 labels: her subset when it has size >=j, or a single label covering all smaller subsets. Interaction cannot beat this label protocol. In particular deciding primality here is exactly j=1 and costs n bits. At the other extreme testing H=3^n costs one bit. Near the middle, for odd n and j=(n+1)/2, the rank is exactly 2^(n-1) but the zero leaf forces the cost *up* to n. This is the case where the distinction between raw rank and the number of valid transcripts changes the exact answer.

This is the precise sense in which counting possible answers misses the obstruction: it ignores which pairs a transcript can group without losing the ability to answer after gluing. A geometric application has to match the model (input access, error notion and communication resource) before a lower bound can contradict a protocol.

```js
function ht(n,x,y){
 const N=3*n;
 function edge(i,j){
  const p=Math.floor(i/3),q=Math.floor(j/3);if(p!==q)return p<q;
  const a=i%3,b=j%3;
  if(a>b)return !edge(j,i);
  if(a===0&&b===2)return false;
  return !!(((a===0?x:y)>>p)&1);
 }
 const d=Array.from({length:1<<N},()=>Array(N).fill(0));
 for(let i=0;i<N;i++)d[1<<i][i]=1;
 for(let s=1;s<1<<N;s++)for(let i=0;i<N;i++)if(d[s][i])for(let j=0;j<N;j++)if(!(s>>j&1)&&edge(i,j))d[s|1<<j][j]+=d[s][i];
 return d.at(-1).reduce((s,u)=>s+u,0);
}
function wt(x){let s=0;for(;x;x&=x-1)s++;return s}
for(let n=1;n<=3;n++)for(let x=0;x<1<<n;x++)for(let y=0;y<1<<n;y++)
 if(ht(n,x,y)!==3**wt(x&y))throw Error("tournament");
for(let n=2;n<=7;n++){
 const N=1<<n;for(let x=0;x<N;x++)for(let y=0;y<N;y++){
 let u=x&y,k=wt(u),s=0;for(let v=u;v;v=(v-1)&u){const d=wt(v);s+=d*(-1)**(d-1);}
 if(s!==+(k===1))throw Error("prime predicate Möbius");
 }
}
```
