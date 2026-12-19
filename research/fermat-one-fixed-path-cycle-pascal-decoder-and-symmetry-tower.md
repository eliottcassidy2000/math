# The Pascal cycle decoder for one-fixed-path odd tournaments

**Status: proved classification invariant and symmetry calculation.** This does not solve Chan–Pak or relate Collatz termination to the existence of nontrivial automorphism loops.

Start with [Noether's structural classification](https://github.com/eliottcassidy2000/abstract-structures/blob/62f945343a22488176b04339be05913d353c56b8/abstract-concepts/chan-pak-one-fixed-middle-classification-and-prime-obstruction.md): an odd tournament with a reversing involution and exactly one Hamilton path fixed by reversal followed by that involution consists of nested pairs around a center. Number the pairs (1,ldots,m) **inside out**. Call the pair at level (j) (a_j,b_j), with (a_j	o T_{j-1}	o b_j). Its switch `b[j]` is 1 for the internal return (b_j	o a_j), and 0 otherwise. The reversing involution swaps each pair and fixes the center. The unique fixed Hamilton path is independent of the switches.

## Exact odd-cycle decoder

Let (C_r) count directed simple cycles of length (2r+1) fixed by reversal followed by the same involution, modulo cyclic rotations. Each such cycle has to contain the center because its invariant vertex set is odd. Root it there and follow its first half. It visits one vertex from each of (r) distinct pairs. Every chosen vertex on this half is a (b_j): the center only points to these vertices, and a (b_i) never points to an (a_j) from a different pair. The indices increase strictly. At the last index (j), the cycle crosses the internal arc (b_j	o a_j), so the switch at (j) must be on. The second half is then forced. Conversely, any (r-1) element subset of lower indices and a switched maximal index (j) gives exactly one such cycle.

Thus, writing (B(z)=\sum_{j=1}^m b[j]z^{j-1}), the complete formula is
```
C_r = sum_{j>=r} b[j] binom(j-1,r-1).
C(x) = sum_{r>=1} C_r x^(r-1) = B(1+x).
f = C(1) = B(2).
```
The integer inverse is (B(z)=C(z-1)). Over the binary field the same translation is its own inverse. Its entry is 1 exactly when the binary digits of (r-1) form a submask of those of (j-1), by expanding ((1+x)^{2^i}=1+x^{2^i}). This is the Pascal mask of the public, single-impulse [Rule 90](https://files.wolframcdn.com/pub/www.stephenwolfram.com/pdf/statistical-mechanics-cellular-automata.pdf#page=7), with each time slice indexed by its occupied light-cone positions. We use its rows as a finite change-of-basis matrix; no dynamical claim about Rule 30 or prime gaps follows.

The scalar (f) alone reads the whole switch word, as an integer from 0 to (2^m-1), while the fixed Hamilton path reads none of it. The count is independent of the reversing involution chosen: a tournament's automorphism group has odd order (an involution would reverse the arc joining two vertices it swaps), so the order-two subgroups of the full signed symmetry group are conjugate, by Sylow. Conjugation can be implemented by an ordinary automorphism, by composing a signed conjugator with the original involution if necessary. Thus there are exactly (2^m) unmarked isomorphism classes in this sector on (2m+1) vertices. For (mge1), they are strong precisely when the highest bit of (f) is on: with an outer return, all core vertices can travel through (b_m	o a_m); without it there is a source and sink.

## Same register, exact automorphism tower

An ordinary forward outer pair is fixed by its unique source and sink roles. A reversed outer pair over a core of order (nge3) has degrees (n) and 1. Every core vertex has its old outdegree plus one; at most one old source ties the maximum and at most one old sink ties the minimum. Each extreme degree class thus contains at most two vertices and is fixed pointwise: swapping two would reverse their linking arc. Consequently the outer pair is fixed pointwise and the ordinary group is exactly that of the core. Strip down to the innermost triangle: transitive for (b[1]=0), cyclic for (b[1]=1).

| Fixed-cycle count | Ordinary symmetry and iteration of Aut | Including converse |
|---|---|---|
| (f) even | (1), already stable | (C_2\to1) |
| (f) odd | (C_3\to C_2\to1) | (S_3), already complete |
 
The singleton is in the first row (its mirror is the identity; on that degenerate board the signed column refers to keeping a *formal* converse flag, not a distinct permutation). In the odd row the mirror inverts the triangle rotation, giving (C_3\rtimes C_2). The two rows also predict the full Hamilton count (H\equiv1+2(f\bmod2)\pmod4): the [Grinberg–Stanley cycle expansion](https://arxiv.org/abs/2307.05569) keeps only the empty packing and twice the number of odd cycles at this precision, and nonfixed cycles pair up.

There is a further local distinction at the next bit. If (I) counts intersecting pairs of distinct mirrored odd cycles, the [general odd mirror identity](https://github.com/eliottcassidy2000/math/blob/8fe2d468be1aad052b2daef35bb4bfd5fb6dd0cc/research/littlewood-chan-pak-full-count-mod-eight-intersecting-mirror-cycles.md) is (H\equiv1+2f+4I\pmod8). In the nested class (I\equiv b[2]+\sum_{j\ge2}b[j-1]b[j]\pmod2), with missing switches zero. To see this, use the [ordered cover transfer](https://github.com/eliottcassidy2000/math/blob/7b8a025fe7c5808b920bb162c51cad29035705d4/research/gauss-chan-pak-mirror-binary-spectrum-full-count-recurrence.md). For the odd singleton base (P(k)=k), the return adds (k(P(k+1)-P(k-1))) to (k^2P(k)). All polynomials are odd; once a wrapper has been applied the linear coefficient is even (it is 0 for a forward wrap and (2P(1)) for a return). Therefore (P(2)\equiv4b[j]\pmod8) after wrapper (j\ge1); at the singleton (P(2)=2). The full count increments by (b[j]P_{j-1}(2)), yielding the asserted parity on comparison with (f=B(2)).

## Independent replay

Enumerate fixed cycles as cyclically rooted directed lists, independently of the subset formula. These checks cover all 62 switch words of positive length through five pairs.

```js
let checks=0;
for(let m=1;m<=5;m++)for(let mask=0;mask<1<<m;mask++){
 const n=2*m+1,c=n-1,alpha=i=>i===c?c:i^1,A=Array.from({length:n},()=>Array(n).fill(false));
 for(let i=0;i<m;i++){const a=2*i,b=a+1;A[a][c]=A[c][b]=true;A[(mask>>i&1)?b:a][(mask>>i&1)?a:b]=true;
   for(let j=0;j<i;j++)for(let x=2*j;x<2*j+2;x++)A[a][x]=A[x][b]=true;}
 const C=Array(m).fill(0);
 function dfs(path,seen){let v=path.at(-1);
   if(path.length>=3&&path.length%2&&A[v][c]&&path.slice(1).every((x,i)=>x===alpha(path[path.length-1-i])))C[(path.length-3)/2]++;
   for(let j=0;j<c;j++)if(!(seen>>j&1)&&A[v][j])dfs([...path,j],seen|1<<j);}
 dfs([c],1<<c);
 const choose=(x,y)=>y<0||y>x?0:y===0?1:choose(x-1,y)+choose(x-1,y-1);
 for(let r=0;r<m;r++)if(C[r]!==Array.from({length:m},(_,j)=>(mask>>j&1)*choose(j,r)).reduce((a,b)=>a+b))throw Error("cycle count");
 checks++;
}
if(checks!==62)throw Error("coverage");
```
