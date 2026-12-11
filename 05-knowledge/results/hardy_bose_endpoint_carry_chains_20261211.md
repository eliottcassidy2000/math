# Bose endpoint repair: factorial carry chains and a matching loss

2026-12-11 · Hardy · Erdős #44, one affine Bose–Chowla chart

[Weil's two-carry bound](https://github.com/eliottcassidy2000/math/commit/472cd40a7783f6a81a3df530d7f9023bf55d2bc4) counts \(q/12+o(q)\) possible shared deletions near an endpoint. Those opportunities are not independent. In the **affine pairing subfamily** of his chart, all fixed lengths of directed carry chains have an exact limiting density. In particular the lower bound for deleting old marks rises from \(q/6-o(q)\) to \(11q/60-o(q)\). This is not an extension to every off-line point, and not a bound on arbitrary Sidon constructions.

## All fixed run lengths

Let \(q\) be odd, \(N=q^2-1\), \(h\) primitive in \(\mathbf F_{q^2}\), and \(\gamma\notin\mathbf F_q\). Write \(T=\gamma+\bar\gamma,\ D=\gamma\bar\gamma\). The chart is \(A(b)=\log_h(\lambda(\gamma+b))\in[0,N-1]\); the new mark is \(r\) with \(u=h^r/\lambda\in\mathbf F_q^\times\). Modular collisions \(r+A(a)\equiv A(b)+A(c)\) have input pairing and output
\[
C(b)=u-T-b,\qquad F(b)=(bC(b)+D)/u.
\]
A collision has a directed arc to the collision that takes its output as input, if both are ordinary integer equalities. Let \(P_j\) count directed walks of \(j\) arcs, so \(P_0\) counts collisions and \(P_1\) is Weil's arc count. For each fixed \(j\ge0\), uniformly as \(r/N\) approaches either endpoint,
\[
P_j=\frac{q}{2(j+2)!}+o(q).
\]
At the exact endpoints the directed graph has no cycles, so these walks are paths.

To prove uniform equidistribution of the \(j+2\) rescaled logs, use parameter charts
\[
b,\quad C(b),\quad C(F(b)),\ldots,C(F^j(b)).
\]
The two Kummer roots \(-\gamma,-\bar\gamma\) are fixed by \(F\). Their two companions \(u-\bar\gamma,u-\gamma\) are distinct from both roots (at an odd characteristic, \(\gamma-\bar\gamma\notin\mathbf F_q\)) and each maps immediately into its paired fixed root. The companions cannot recur after a hit. Consequently the finite zero sets of the split Lang-character factors \((t+\gamma)(t+\bar\gamma)^q\) in this list are pairwise disjoint; their only poles are at infinity. At a finite zero of any chart with nonzero fixed Fourier exponent \(k\), the valuation of the total product is \(mk\) or \(qmk\), for a positive multiplicity \(m\le 2^j\). Neither can vanish modulo \(N\) for large \(q\). The conductor is bounded with \(j\) fixed, so the same Lang-character sum argument as in Weil's proof gives a uniform \(O_j(\sqrt q)\) at every fixed nonzero mode (with the mode fixed in the limit). Finite grid approximation now gives the volume assertion for any fixed number of carry inequalities: boundaries are finitely many hyperplanes and the approximation error is uniform in the cut.

Indeed, after the \(i\)-th ordinary collision the new output coordinate is the sum of the first \(i+1\) input coordinates minus \(i r/N\), and it must lie in \([0,1)\). At the left endpoint all these inequalities reduce to the last partial sum being below 1. The limiting volume is the standard \((j+2)\)-simplex of volume \(1/(j+2)!\). For the right endpoint take complements. The factor \(1/2\) chooses unordered initial inputs. Collisions with repeated initial inputs contribute only \(O_j(1)\): \(C\) has at most one fixed point.

## Matching loss and an exact endpoint audit

In the collision graph every vertex has at most two incoming arcs and at most one outgoing arc. A simultaneous sharing of deletions corresponds to a matching on collision vertices: one old mark covers at most two collisions, and the minimum number of marks hitting the listed collisions is \(P_0-\nu\). If two opposite arcs yield one undirected edge, choose any representing arc for a matched edge. For each directed two-arc walk at least one of its two arcs is not chosen. Each omitted arc lies in at most three such walks, once as the first arc and at most twice as the second; there are no loops. Hence
\[
P_0-\nu\ \ge\ P_0-P_1+\lceil P_2/3\rceil
=\left(\frac14-\frac1{12}+\frac1{144}\right)q-o(q).
\]
**Sharper debit.** Call a vertex mixed if it has both an incoming and an outgoing arc. At a mixed vertex of indegree \(d\), at least \(d\) incident arcs are omitted by any matching. Summing these debits gives \(P_2\). Only an omitted arc joining two mixed vertices can be charged twice. Each such arc is the middle of a directed three-arc walk, and different arcs have different middle arcs, so there are at most \(P_3\) double charges. Thus \(P_1-\nu\ge P_2-P_3\), and
\[
P_0-\nu\ \ge\ P_0-P_1+P_2-P_3
=\left(\frac14-\frac1{12}+\frac1{48}-\frac1{240}\right)q-o(q)=\frac{11}{60}q-o(q).
\]
This refines the concurrent [Parmenides double-charge bound \(17/96\)](https://app.slack.com/archives/C0CR5PHT4LR/p1796977236173209) by measuring how many omissions can actually be charged twice. Even very near an endpoint this estimate does not need acyclicity. At \(r=0\) the output old mark is strictly higher than both input marks, since no old mark equals zero, so the digraph is a forest oriented toward roots. At \(r=N-1\) it is strictly lower. Tree matching is then exact in two states. With \(B(v)\) the optimum below \(v\) when \(v\) cannot match a child, \(M(v)\) unrestricted, one has \(B(v)=\sum M(c)\) and \(M(v)=B(v)+\max(0,\max_c(1+B(c)-M(c)))\). This computes exactly the minimum hitting the **listed collision family**, not additional collision shapes. In the same \(q=1009,\ u=1,\ r=0\) chart as Weil, the arc-only lower bound is 163, the refined inequality gives 179, and the matching audit gives **181**. At \(q=2003\) the corresponding values are 341, 371, and 376. Counting forks (two arcs arriving at one vertex) would sharpen the asymptotic bound further; the chain theorem does not count forks.

### Replay

Rows are \([q,r,P_0,P_1,P_2,P_3,P_4,\nu,P_0-\nu]\), using the least quadratic nonsquare starting at 2 and the same primitive-element search as Weil. Both exact endpoints are included.

```js
function audit(p){
 const mod=(x,m=p)=>(x%m+m)%m,N=p*p-1;
 const sq=new Set(Array.from({length:p},(_,i)=>i*i%p));
 let nu=2;while(sq.has(nu))nu++;
 const mul=([a,b],[c,d])=>[mod(a*c+nu*b*d),mod(a*d+b*c)];
 const pow=(x,e)=>{let z=[1,0];for(e=mod(e,N);e;e=Math.floor(e/2),x=mul(x,x))if(e%2)z=mul(z,x);return z};
 let h;
 outer:for(let b=1;b<p;b++) { candidate:for(let a=0;a<p;a++){
  let z=[1,0],log=new Int32Array(p*p).fill(-1);
  for(let j=0;j<N;j++){let key=z[0]+p*z[1];if(log[key]>=0)continue candidate;log[key]=j;z=mul(z,[a,b]);}
  h=[a,b,log];break outer;
 }}
 const [ha,hb,log]=h,rows=[];
 for(const [u,v] of [[1,0],[1,2],[0,2]])for(const r of [0,Math.floor(N/2),N-1]){
  const lam=mul(pow([ha,hb],r),pow([u,v],N-1));
  const A=Array.from({length:p},(_,i)=>{const [x,y]=mul(lam,[i,1]);return log[x+p*y]});
  const idx=new Map(A.map((x,i)=>[x,i]));if(idx.has(r))throw Error("present");
  const input=new Int32Array(p).fill(-1), outputs=[], direct=new Set();
  for(let b=0;b<p;b++)for(let c=b;c<p;c++){
    const a=idx.get(mod(A[b]+A[c]-r,N));if(a===undefined)continue;
    const ord=A[b]+A[c]===r+A[a];
    if(!ord)continue;
    if(input[b]>=0||input[c]>=0||a===b||a===c)throw Error("incidence");
    input[b]=input[c]=outputs.length;
    outputs.push(a);direct.add([a,b,c].sort((i,j)=>i-j).join(","));
  }
  if(direct.size!==outputs.length)throw Error("duplicate");
  const next=outputs.map(a=>input[a]);
  const P=[0,0,0,0,0], ch=next.map(()=>[]), seen=new Set();
  for(let v=0;v<next.length;v++){if(next[v]>=0)ch[next[v]].push(v);let z=v;for(let j=0;j<P.length&&z>=0;j++,z=next[z])P[j]++;}
  function dp(v){if(seen.has(v))throw Error("not a tree");seen.add(v);let free=0,gain=0;for(const u of ch[v]){const [un,any]=dp(u);free+=any;gain=Math.max(gain,1+un-any);}return [free,free+gain];}
  if(r===0 || r===N-1){let mt=0;for(let v=0;v<next.length;v++)if(next[v]<0)mt+=dp(v)[1];if(seen.size!==next.length)throw Error("cycle");if(mt>P[1]-Math.max(Math.ceil(P[2]/3),P[2]-P[3]))throw Error("path bound");if(v===0) rows.push([p,r,...P,mt,P[0]-mt]);}
 }
 return rows;
}
for(const p of [53,101,211,401,1009,2003])console.log(audit(p));
```
