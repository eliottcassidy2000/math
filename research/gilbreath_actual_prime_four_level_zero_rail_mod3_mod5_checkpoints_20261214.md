# Four-level zero strips in actual prime gaps: a mod-3/5 checkpoint argument

Let \(g_i=(p_{i+1}-p_i)/2\) for an increasing list of odd primes, not necessarily consecutive, and write \(Dg_i=|g_{i+1}-g_i|\). Suppose a block of \(D^2g\) is zero, and on its full supporting gap window \(Dg\) has constant value \(d>0\). If the gap window uses at most four levels in its \(d\)-spaced ladder and \(\gcd(d,15)=1\), then the zero block has length \(O(\log(2+H))\), where \(H=\max g_i\) in the window. The argument applies to the actual prime-gap array. It is independent of any statistical model and does not use prime consecutiveness. More precisely the proof finds a positive integer \(S\le 8H\) such that, for the least odd prime \(q\nmid S\), the window has at most \(8q+32\) gaps when the source primes exceed \(q\) and 5. The unconditional small-source adjustment is at most \(q+5\) more. If modulo 5 the macrograph is acyclic, at most 18 gaps suffice without choosing \(q\).

This treats one portion of the zero-block hypothesis in the [Chase–Hunter–Tao deterministic inverse theorem](https://arxiv.org/html/2607.08712v1#S1.SS4). It does not give a bound at unrestricted depth, or for wide ladders, or for all \(d\). The earlier [periodic-prime rail](https://github.com/eliottcassidy2000/math/blob/main/research/gauss_gilbreath_depth_two_zero_periodic_rail_transfer_20261213.md) handles the two-level alternating case. With four levels genuine branching can occur, so disappearance of that branching cannot be assumed. The useful preserved coordinate is the **span between certain checkpoints**, not the whole gap word. This also uses the [marked odd-color atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-disjoint-triangles-odd-phase-colors.md): transport of prime position residues matters in addition to gap colors.

## Modulo 3 forces the allowed return words

Assume first that all source primes exceed 5. Record source positions as \(p_i/2\) in odd residue fields. Modulo 3, a nonzero half-gap step changes the source residue from one nonzero residue to the other. After ignoring the zero steps, the nonzero step signs must therefore alternate. Since \(3\nmid d\), the gap ladder walk cannot reverse at a level divisible by 3: its neighboring gap levels would then be the same nonzero step, with just one zero step between them.

A ladder with at most three sites either alternates on two adjacent levels after dropping at most an endpoint on each side, or has a forced four-step period. In the latter case the middle level is zero mod 3; it must be crossed and the two extreme levels must reverse back into it. A four-site ladder whose bottom and top are both zero mod 3 also reduces to alternating on the middle two levels. For any fixed positive gap word of period \(r\le4\), take its period sum for \(S\). A checkpoint in every period then advances by the same nonzero increment modulo the first odd prime not dividing \(S\), so there are at most \(q-1\) consecutive checkpoints.

In the other four-site case, choose the orientation of the ladder so its phases divided by its signed step \(d'\in\{d,-d\}\) are \(1,2,0,1\). Write the four positive levels as \(a,a+d',a+2d',a+3d'\). At level \(a+d'\), the next return is either one of the words below, with the final copy of the return level left for the next word:
\[
 P=(a+d',a),\qquad
 Q=(a+d',a+2d',a+3d',a+2d').
\]
The zero level \(a+2d'\) must be crossed, and the extreme levels must turn. Dropping at most three gap entries at each end leaves a word concatenated from these two packets. Their spans are \(S_P=2a+d'\) and \(S_Q=4a+8d'\).

## Modulo 5 forces constant-span checkpoints even in the branching case

Scale the source coordinate by the inverse of \(d'\) modulo 5, and put \(\alpha=a/d'\bmod5\). The following lists the directed packet edges that lie in strongly connected components with a cycle; all other edges are one-way transients. An edge tests **all** source positions in its packet, not just the endpoints.

| \(\alpha\) | recurrent packets | checkpoint span |
|---:|---|---:|
| 0 | one cycle \(1\xrightarrow{P}2\xrightarrow{P}3\xrightarrow{Q}1\) | \(2S_P+S_Q\) |
| 1 | at anchor 4, either \(PQ\) or \(QP\) returns to 4 | \(S_P+S_Q\) |
| 2 | only \(P\)-loops, at 1, 3, 4, with no path from one loop to another | \(S_P\) |
| 3 | only \(Q\)-loops, at 2, 3, 4; a path can pass from the loop at 2 to the loop at 4 | \(S_Q\) |
| 4 | no cycle | none |

At \(\alpha=1\) the raw word can branch at every anchor. Both branches nonetheless sum to exactly the same integer, which is the missing coordinate for using a second prime. At \(\alpha=3\) use the bound separately on at most two runs of loops. At \(\alpha=0\), align to successive returns to state 1 and discard at most a partial circuit at each end. At \(\alpha=4\), the path has at most three packet edges. The replay below gives the full graph for all five rows.

Each indicated checkpoint is an actual prime position, and each completed cycle packet of the relevant type advances its half-prime position by \(S\) as an integer. Modulo \(q\nmid S\), \(q\) consecutive equally spaced checkpoints would include zero, impossible above \(q\). Complete packets account for at most \(8(q-2)\) gaps in each row of the table, including the two shorter loop runs in the last recurrent row. The end fragments and transient edges fit the stated uniform margin of 32. In every row \(0<S\le8H\). The elementary prime-product estimate gives \(q\ll\log(2+H)\). The same proof also disposes of an extra case: if \(5\mid d\) but \(5\nmid a\), the raw gap residues are one fixed nonzero step mod 5, so there cannot even be four gap steps in this window above 5.

## Replay on actual prime windows

The scan below checks the graph and takes a single sieve of primes up to two million, then checks the longest eligible strips in each ladder width. Its longest four-level example has seven zeros at depth two, from consecutive primes 55793 through 55843 with half-gaps \(3,4,3,2,1,2,3,4,3\). Here both return words appear in the strip, so the proof cannot simply declare the rail to use a single return word. This finite example does not certify optimality for primes beyond the scanned range.

```js

function screen(p,a){
 const P=[a+1,a],Q=[a+1,a+2,a+3,a+2],m=x=>(x%p+p)%p, E=[];
 for(let x=1;x<p;x++)for(let j=0;j<2;j++){
  let y=x;const W=j?Q:P;
  if(W.every(k=>(y=m(y+k))!==0))E.push([x,y,j]);
 }
 const cyc=E.filter(([x,y])=>{
  let S=new Set([y]);for(let n=0;n<p;n++)for(const [u,v] of E)if(S.has(u))S.add(v);
  return S.has(x);
 });
 return {E,cyc};
}

function finite(N=2000000){
 const C=new Uint8Array(N+1),P=[];for(let i=2;i<=N;i++)if(!C[i]){if(i>5)P.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)C[j]=1;}
 const G=P.slice(1).map((v,i)=>(v-P[i])/2), best=[null,null,null,null,null];
 for(let L=0;L+2<G.length;L++){
  const d=Math.abs(G[L+1]-G[L]);if(!d||d%3===0||d%5===0)continue;
  let a=Math.min(G[L],G[L+1]),b=Math.max(G[L],G[L+1]);
  for(let R=L+2;R<G.length&&Math.abs(G[R]-G[R-1])===d;R++){
   a=Math.min(a,G[R]);b=Math.max(b,G[R]);const k=(b-a)/d+1;if(k>4)break;
   if(R-L>(best[k]?.[0]??0))best[k]=[R-L,L,R,d,G.slice(L,R+1),P.slice(L,R+2)];
  }
 }
 return best.filter(Boolean).map(([len,i,j,d,G,P])=>({zeros:len-1,d,G,P}));
}
const graph=Array.from({length:5},(_,a)=>screen(5,a).E);
const expected=[
 [[1,2,0],[1,4,1],[2,3,0],[3,4,0],[3,1,1]],
 [[1,4,0],[2,4,1],[4,2,0],[4,1,1]],
 [[1,1,0],[1,2,1],[3,3,0],[4,4,0]],
 [[2,4,0],[2,2,1],[3,3,1],[4,1,0],[4,4,1]],
 [[2,1,0],[3,2,0],[3,2,1],[4,3,0]]
];
if(JSON.stringify(graph)!==JSON.stringify(expected))throw Error("bad packet graph");
if(finite().map(x=>x.zeros).join()!=="4,6,7")throw Error("prime window scan");
```
