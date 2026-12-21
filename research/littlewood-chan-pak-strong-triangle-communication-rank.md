# Two private triangle flips give an exact bit lower bound even in strong tournaments

The [Tate preprint, §1.3](https://github.com/openai/math/blob/main/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/paper.pdf) proposes a specific resource contradiction: large-order Brauer classes would give a matching-vs-wrong-guess rank gap; tensor products suppress the aggregate wrong-shift error; and simultaneous small-block descriptions would make approximate exchange of two messages too cheap. This note tests the analogous *resource* step, in a different model (ordinary deterministic bits), for Chan–Pak. It extends the [rooted H and two-slot transfer](https://github.com/eliottcassidy2000/math/blob/2aea58eb48e60b19bf46ca4df123b99b056b6fb5/research/gauss-chan-pak-moving-terminal-root-noncommuting-transfer.md), and uses the same split-input discipline as our [late-witness Disjointness restriction](https://github.com/eliottcassidy2000/math/commit/4ae473843c4a11c0bf7558ba2d11455eb83d1cc7).

## Strong splice

Alice has x, Bob y, independently arbitrary length-r bit vectors. In triangle i start with the transitive order 0→1→2, with 0→2. Alice reverses 0→1 iff x_i=1; Bob reverses 1→2 iff y_i=1. Only (1,1) makes a cycle. Order-join the triangles to form A, then add singletons b,c with A→b→c→A. The resulting 3r+2 vertex tournament is strong for r≥1. Every nonpublic arc is owned by exactly one party.

Write h for Hamilton path count and f=F2 for the number of ordered pairs of spanning path slots, allowing empties: f(A)=sum over S of h(S)h(A−S). The empty tournament counts as one. A transitive triangle has (h,f)=(1,8) and a cycle has (3,12): six proper nonempty cuts contribute 1 each, the two others contribute h each. Both h and f multiply under an order join, as every path slot splits uniquely into a prefix and suffix with the prescribed block order.

The strong splice has count h+f. Three cyclic positions of a contiguous A give 3h; the only other block pattern is A,b,c,A with both A-slots nonempty, giving f−2h. Thus, if k=|x∩y|, the strong count is
```
H = 3^k + 8^(r−k) 12^k.
```
This is strictly increasing in k. By contrast, modulo two the whole matrix is constant, as is the parity readout for every tournament in the family. Along the same line, a split-input parity-only Gilbreath/Rule-90 wall bit costs at most one bit when only Bob needs the output: Alice sends the XOR of her named sites in the fixed Pascal stencil. Which observable is recovered matters more than the number of hidden boards.

## Exact cost and what does not follow

The communication matrix over the reals is
```
[[1,1],[1,3]] ⊗r + [[8,8],[8,12]] ⊗r.
```
Here ⊗r denotes r-fold Kronecker power. Both local matrices are symmetric positive definite (determinants 2 and 32), so their tensor powers and their sum are positive definite. The rank is exactly 2^r despite there being only r+1 outputs. A deterministic protocol of cost B partitions the inputs into at most 2^B transcript rectangles. Even if only Bob outputs, on each rectangle the answer is a function of Bob's column alone, so each restricted output matrix has rank at most one. Hence B≥r, and sending x achieves r.

This lower bound also survives the promise that the count avoids *any fixed odd integer m*, for all large enough r: the smallest count 1+8^r eventually exceeds m. Thus merely assuming a hole in the spectrum cannot give a shortcut for this split-input problem. This does not rule out other reductions. To mimic Tate, a candidate proof has to derive a compression **of the marked transfer or another universal task** from a missing m, not merely count fewer scalar outputs. No Chan–Pak or Gilbreath conjecture is proved here.

## Replay

Direct subset DP on every pair through r=3 (84 strongly connected tournaments):

```js
function replay(){let checked=0;
 for(let r=1;r<=3;r++)for(let x=0;x<2**r;x++)for(let y=0;y<2**r;y++){
  const n=3*r+2,b=n-2,c=n-1;
  const dir=(i,j)=>i>j?!dir(j,i):j===c?i===b:j===b?true: !(j===i+1&&Math.floor(i/3)===Math.floor(j/3)&&((i%3===0?x:y)>>(i/3|0)&1));
  const u=1<<n,V=Array.from({length:u},()=>new Int32Array(n));
  for(let i=0;i<n;i++)V[1<<i][i]=1;
  for(let m=1;m<u;m++)for(let i=0;i<n;i++)if(V[m][i])for(let j=0;j<n;j++)if(!(m>>j&1)&&dir(i,j))V[m|1<<j][j]+=V[m][i];
  const k=(x&y).toString(2).replaceAll("0","").length,H=V[u-1].reduce((a,b)=>a+b,0);
  if(H!==3**k+8**(r-k)*12**k)throw Error(`${x},${y},${H}`);
  checked++;
 }return checked}
console.log(replay());
```
