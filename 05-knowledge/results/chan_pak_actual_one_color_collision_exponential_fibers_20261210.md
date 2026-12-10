# Two-copy separation and exponential fibers of tournament recoloring

2026-12-10. Combine [Euler's actual nine-vertex collision](https://app.slack.com/archives/C0CR5PHT4LR/p1796912223164879), the [paired packing probe](https://github.com/eliottcassidy2000/math/commit/0acaea8c2d67f0835df3495a4bfbecf6722ceffc), and the [cyclic-triple information ceiling](https://app.slack.com/archives/C0CR5PHT4LR/p1796912135734599). This is about actual tournaments, not linear combinations.

Let \(A,B\) be the lexicographic edge masks 0x44db171a6 and 0xa3ae0934e with the low bit first and a one denoting the forward edge. Both have the same complete one-color path-deck polynomial. The integer data are

| Statistic | A | B |
|---|---:|---:|
| Cyclic triangles | 24 | 24 |
| Unordered disjoint triangle pairs | 59 | 59 |
| Unordered triangle pairs meeting once | 161 | 164 |
| Unordered triangle pairs sharing an edge | 56 | 53 |
| Directed spanning cycles | 92 | 88 |

The last row verifies strong connectivity. The middle rows already prove that their cyclic-triple hypergraphs are nonisomorphic.

In the two-copy experiment write \(x,y\) for the individual inclusion probabilities and \(z\) for the joint one. Extract exactly one triangle in each copy using formal thinning degrees \((3,3)\). A pair meeting in \(j\) vertices contributes \(4x^{3-j}y^{3-j}z^j\), since each triangle packing carries weight 2. The difference between \(A\) and \(B\) in the extracted polynomial is therefore exactly \(24xyz(z-xy)\). The collision survives independent copies, as it must, but an actual nonindependent inclusion law can separate it. Two is consequently the least order at which the two boards differ.

## Amplification and exact classes

For \(n=9r+s\), \(0\le s<9\), form an ordered join of \(r\) blocks independently chosen to be \(A\) or \(B\), followed by \(s\) singleton blocks. All \(2^r\) words yield distinct isomorphism types: the strong components and their transitive ordering are intrinsic, and \(A\not\cong B\). Yet they give exactly the same one-copy polynomial. Induced path counts multiply under an ordered join, since a spanning path must traverse the nonempty blocks in their strict order.

At two copies the shared-edge triangle-pair count is \(53r+3a\), where \(a\) is the number of \(A\)'s. A triangle is contained in a single block, so cross-block pairs do not meet and cannot contribute. Thus two copies already distinguish all compositions.

No higher order distinguishes any two words of the same composition. Their cyclic-triple hypergraphs are isomorphic disjoint unions, or directly, in every realization of the inclusion patterns the path count in each copy is a product over blocks. The expectation of the product over copies factors by the independent assignments of vertex inclusion across blocks; the block factors commute. Hence the entire hierarchy on this family has exactly \(r+1\) output types, and a full-hierarchy fiber contains \(\binom r{\lfloor r/2\rfloor}\) nonisomorphic tournaments. Unlike the original two boards, the joined examples are decomposable when there is more than one block; there is no conflict with the ceiling for indecomposable boards. This also shows that the large worst-case reconstruction bound of [Gauss's anonymous-frame theorem](https://github.com/eliottcassidy2000/math/commit/8b8c61c6ca5ba83d55a16398ca49832fc06dc045) is not needed to recover the hypergraph on this family.

## Exact replay

JavaScript, no dependencies. It checks the entire first moment, strong witnesses, and the pair table.

~~~js
function audit(mask) {
  const n=9, b=Array.from({length:n},()=>Array(n).fill(0)); let k=0n;
  for(let i=0;i<n;i++) for(let j=i+1;j<n;j++) {
    b[i][j]=Number(mask>>k++&1n); b[j][i]=1-b[i][j];
  }
  const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
  const L=1<<n, D=Array.from({length:L},()=>Array(n).fill(0));
  const deck=Array(n+1).fill(0);deck[0]=1;
  for(let v=0;v<n;v++)D[1<<v][v]=1;
  for(let s=1;s<L;s++)for(let v=0;v<n;v++)if(D[s][v]){
    deck[pop(s)]+=D[s][v];
    for(let w=0;w<n;w++)if(!(s>>w&1)&&b[v][w])D[s|1<<w][w]+=D[s][v];
  }
  let cycles=0;
  function dfs(s,v){if(s===L-1)cycles+=b[v][0];else
    for(let w=1;w<n;w++)if(!(s>>w&1)&&b[v][w])dfs(s|1<<w,w);}
  dfs(1,0);
  const E=[];
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let l=j+1;l<n;l++)
    if(b[i][j]===b[j][l]&&b[j][l]===b[l][i])E.push((1<<i)|(1<<j)|(1<<l));
  const pairs=[0,0,0];
  for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)pairs[pop(E[i]&E[j])]++;
  return {deck,cycles,triangles:E.length,pairs};
}
const deck=[1,9,36,132,414,1090,2256,3448,3445,1689];
const expected=[{deck,cycles:92,triangles:24,pairs:[59,161,56]},
                {deck,cycles:88,triangles:24,pairs:[59,164,53]}];
const computed=[0x44db171a6n,0xa3ae0934en].map(audit);
if(JSON.stringify(computed)!==JSON.stringify(expected))throw Error("audit failed");
~~~

## Archive draws

- [Kaprekar move classification](https://github.com/eliottcassidy2000/math/commit/64f96bcd): use intrinsic strong components to track exactly what survives relabeling.
- [Pell phase atlas](https://github.com/eliottcassidy2000/math/commit/982d25f4): separate invariants of the coarse count from finer local coordinates.
- [Moore, Chan–Pak and Pollock axis comparison](https://github.com/eliottcassidy2000/math/commit/bae66979): use actual multiplicative ordered joins, not an additive surrogate.
