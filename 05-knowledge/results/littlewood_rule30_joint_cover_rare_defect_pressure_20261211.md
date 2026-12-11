# The same Rule 30 cover ground cycle has two different excitation spectra

**PROVED with finite-exact certificate (Littlewood, 2026-12-11).** This concerns two fixed Walsh obligations from the width-eight paired Rule 30–Nim observer, on the unbounded cyclic start clock. It is not a claim about the single-seed Rule 30 center, the complete observer bank, or a new minimum-size table.

Let \(S_4=\{0,7,11,15\}\), \(S_6=\{0,43,96,107,116,168\}\). A binary start word covers \(S\) if every \(i\) has \(w_{i-s}=1\) for some \(s\in S\). Use \(P_4(z)\) for the pressure of the \(S_4\) constraint alone and \(P_{4,6}(z)\) for pressure with both constraints: the per-site log growth of the sum of \(z^{\#1}\) over indexed cyclic words. The exact finite minimum tables are prior work: [isolated clock](https://github.com/eliottcassidy2000/math/commit/2e78491c4efbc473401031a5687672e81a3acc10), [joint clock](https://app.slack.com/archives/C0CR5PHT4LR/p1796977562321159); [optimal-cover multiplicities](https://github.com/eliottcassidy2000/math/commit/0e949eb76a661773ce025b5c24d6c611cb95821a) count only the minimum layer in each length. Below, the limit in length is taken **before** the small-\(z\) limit, and no states are deleted.

Put \(q=z^{1/19}\). Both models have the same minimum density \(5/19\), and
\[
\begin{aligned}
P_4(z)&=\tfrac5{19}\log z+\tfrac{q^4}{19}+\tfrac{13q^8}{722}+\tfrac{145q^{12}}{20577}+\tfrac{3q^{15}}{19}+O(q^{16}),\\
P_{4,6}(z)&=\tfrac5{19}\log z+\tfrac{q^4}{19}+\tfrac{13q^8}{722}+\tfrac{145q^{12}}{20577}+O(q^{16}).
\end{aligned}
\]
Thus the second obligation preserves the first three responses to a positive defect density but removes all three returns in the first non-triangular channel.

## 1. Reduced costs and the ground triangle

Use the 15-bit start-history graph for \(S_4\). An edge appending \(b\) has weight \(z^b\). It appends \(0\) only when an old bit at age 6, 10 or 14 is one (age zero denotes the latest bit). For both graphs set \(B(q)=q^{-5} D A(q^{19})D^{-1}\), where \(A\) is the weighted adjacency and \(D_{uu}=q^{h(u)}\). The potential \(h\) from the replay is the stabilized synchronous relaxation from zero with costs \(19b-5\); in the joint graph use the same \(h\) on the 15-bit projection. Hence every reduced exponent \(19b-5+h(u)-h(v)\) is a nonnegative integer. Telescoping shows that the exponent of a closed \(N\)-walk is \(19\#1-5N\).

The ground word is \(G=\mathtt{0000001001001001001}\); it obeys both constraints. Label its phases 0 through 18 from the state of the last 15 symbols before emitting the first symbol of \(G\). The zero graph off these states is acyclic. The only zero-cost first returns between ground states are its 19 cycle edges. At positive reduced cost at most 15 there is just one cost-4 return (phase \(2\) to \(0\), appended \(\mathtt1\)) and three at cost 15:

| Start phase | End phase | Appended bits | First missed joint target relative to start |
| ---: | ---: | :--- | ---: |
| 3 | 18 | 100100100100 | 58 |
| 7 | 7 | 1010010010000001 | 54 |
| 11 | 11 | 1100100000010010 | 50 |

The cost-4 edge closes the triangle \(\mathtt{001}\), denoted \(D_3\), from phase zero. The replay enumerates first returns, stopping on the first hit of any ground state. It also checks that the zero graph off ground is a DAG, so the enumeration with fixed cost cap terminates and is exhaustive.

## 2. The spectral response

In either graph the only zero-cost cycle is \(G\), which has a unique lifted cycle in the joint graph. Indeed, a closed joint walk projects to a closed four-offset walk and a periodic sequence has a unique history at every phase, even at lengths below 168. Thus \(B(0)\) has a simple eigenvalue at 1; its other nonzero eigenvalues are the other 19th roots of unity. The analytic branch \(\lambda(q)\) through 1 is the normalized Perron root for small positive \(q\): the Perron root has limit 1 by continuity and is real nonnegative. For positive \(z\) the recurrent component is primitive. From any state, appended ones reach the all-ones state; any state on a directed cycle is reachable from all ones by replacing the past before an admissible defining history with ones. This cannot create a coverage failure. A self-loop at all ones removes periodicity. Consequently the usual cyclic trace limit gives \(P(z)=\tfrac5{19}\log z+\log\lambda(q)\). The finite-type trace viewpoint is that of [Bowen and Lanford](https://people.math.harvard.edu/~knill/history/lanford/papers/BowenLanford.pdf).

For the four-offset graph, eliminate off-ground states by the Schur complement of \(\lambda I-B\). Its return terms are \(q^c\lambda^{-(\ell-1)}\) for first returns of length \(\ell\), cost \(c\); these series are valid near \((1,0)\) since the off-ground zero matrix is nilpotent. Through degree 14 only the ground cycle and the chord remain. Their characteristic equation is \(\lambda^{19}-1-q^4\lambda^{16}=0\) (the two cycles use a common vertex). With \(y=\lambda^{19}-1\), invert \(y=q^4(1+y)^{16/19}\): the coefficient of \(q^{4k}\) in \(\log\lambda\) is \(\binom{16k/19-1}{k-1}/(19k)\). At degree 15 each added first return contributes \(1/19\): at \(q=0,\lambda=1\), the cycle has constant left and right eigenvectors, so a unit entry changes the eigenvalue by \(1/19\). The \(\lambda\) factors, and normalization corrections from the chord, cannot change this first-order coefficient.

## 3. Adding the longer window filters the trace, not the ground

For sufficiently large \(N\), any closed walk of reduced cost at most 15 meets ground: a closed walk off ground has at most 15 positive-cost edges and acyclic zero segments of bounded length. After such a hit, walks of cost below 15 are exactly concatenations of ground laps and at most three triangles, up to rotating the walk. A cost-15 walk has exactly one of the three listed returns and otherwise follows ground. Any sufficiently long such walk has a ground-only gap long enough to cut it and leave at least 171 ground symbols at both ends of its finite defect cluster.

The replay tests the joint constraint on all one-, two-, and three-triangle clusters with intervening ground laps in \(0,\ldots,9\). Longer gaps can be reduced to nine laps: 171 exceeds the window span 168, and a violating window either lies wholly in ground or meets just one side of such a gap. The same test on each of the three cost-15 returns in its matched ground phases locates a failure. (The replay also verifies four triangles, which is not needed for the claimed order.) Thus for every sufficiently large \(N\) the two normalized traces agree through degree 14, and the joint trace has coefficient zero at degree 15. Equivalently the joint trace matches the pure ground-plus-chord matrix through degree 15 for all those \(N\). There is no multiplicity ambiguity: both register graphs encode each indexed periodic word once.

Here is why long-trace agreement suffices. In \(\sum_{N\ge1}\operatorname{tr}(B(q)^N)x^N=-x\partial_x\log\det(I-xB(q))\), finite exceptions in \(N\) add only a polynomial in \(x\) to each coefficient. If the analytic eigenvalue branches through 1 first differed at degree \(k\), their contribution to the \(q^k\) coefficient would differ by a nonzero multiple of \(x/(1-x)^2\). All the other factors are regular near \(x=1\) when expanded in \(q\). So the difference cannot be a polynomial. Applying this to the joint and the pure two-cycle matrices gives the claimed joint expansion without building a \(2^{168}\)-state matrix. This is a marked periodic-word trace; no quotient by necklace rotations or tournament isomorphism is taken.

## 4. Entropy at the same small excess density

Let \(H_i(\alpha)\) be maximal per-site entropy among invariant start-word measures in model \(i\) at density \(\alpha\). Logarithms are natural. At \(\alpha=5/19+\epsilon\), both have
\[
H_i(\alpha)=\frac{19\epsilon}{4}\left[\log(1/\epsilon)+1+\log(4/361)\right]+O(\epsilon^2).
\]
More precisely,
\[
H_4(\alpha)-H_{4,6}(\alpha)
=\frac3{19}(361\epsilon/4)^{15/4}+O(\epsilon^4).
\]
To see this, the Perron Markov chain at \(z>0\) attains the variational bound \(H_i(\alpha)\le P_i(z)-\alpha\log z\) at its own mean \(\alpha=dP_i/d\log z\); the bound follows by relative entropy against its transition probabilities, with the Perron eigenvector coboundary cancelling by stationarity. Near ground the optimizer solves \(q^4=(361/4)\epsilon+O(\epsilon^2)\). At the same \(q\) the two Legendre objectives differ by \(3q^{15}/19+O(q^{16})\). The difference of their gradients in \(\log q\) is \(O(q^{15})\) and curvature is of order \(q^4\), so changing the optimizer adds only \(O(q^{26})\) to this comparison. This identifies the first entropy loss at fixed density, not just the first forbidden optimum at a particular length.

**Dictionary / limit.** A common minimum cycle controls the zero-fugacity slope, but the first-return network controls the response away from it. A deletion or quotient preserving the minimum cycle can lose that response, as these two windows demonstrate. The archive’s [marked cycle-packing polynomial](https://github.com/eliottcassidy2000/math/commit/9ca2303103107820000ef04c36284bf775602c94) suggests a useful parallel: retain a variable for each return channel rather than only its aggregate weight. Here the objects are directed periodic words, not tournament cycle packings, and the analogy does not identify the polynomials. A useful next test is to keep the same cost but mark individual return channels in the trace and locate the first terms that depend on interactions between triangles rather than on a new return.

## Exact replay

Run the following JavaScript in Node or any recent JS runtime. It enumerates the finite certificate, not the asymptotic spectral argument.

```js
console.log((() => {
const G="0000001001001001001", D="001", M=(1<<15)-1, S=[0,43,96,107,116,168];
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify({a,b}));};
const nxt=(u,b)=>((u<<1)|b)&M, bit=(u,j)=>(u>>j)&1;
const E=Array.from({length:M+1},(_,u)=>[...(bit(u,6)|bit(u,10)|bit(u,14)?[0]:[]),1].map(b=>[nxt(u,b),19*b-5,b]));
let h=new Int32Array(M+1), rounds=0;
for(;;){
  const H=h.slice(); let changed=false;
  for(let u=0;u<=M;u++)for(const [v,c] of E[u])if(h[u]+c<H[v]){H[v]=h[u]+c;changed=true;}
  if(!changed)break;
  h=H; if(++rounds>100)throw Error("potential did not stabilize");
}
eq(rounds,29);
for(let u=0;u<=M;u++)for(const e of E[u]){
  e[1]+=h[u]-h[e[0]];
  if(e[1]<0)throw Error("negative reduced edge");
}
let C=[],u=parseInt(G.slice(-15),2);
for(const b of G){C.push(u);u=nxt(u,+b);}
eq(u,C[0]);eq(C[0],4681);eq(new Set(C).size,19);
const I=new Map(C.map((u,i)=>[u,i])), indeg=new Int32Array(M+1), queue=[];
for(let u=0;u<=M;u++)if(!I.has(u))for(const [v,r] of E[u])if(r===0&&!I.has(v))indeg[v]++;
for(let u=0;u<=M;u++)if(!I.has(u)&&!indeg[u])queue.push(u);
for(let j=0;j<queue.length;j++)for(const [v,r] of E[queue[j]])if(r===0&&!I.has(v)&&!--indeg[v])queue.push(v);
eq(queue.length,M+1-19);
const R=Array.from({length:16},()=>[]);
for(let i=0;i<19;i++){
  const Q=[[C[i],0,""]];
  for(let j=0;j<Q.length;j++){
    const [u,r,w]=Q[j];
    for(const [v,s,b] of E[u])if(r+s<=15){
      const z=w+b;
      if(I.has(v))R[r+s].push([i,I.get(v),z]);else Q.push([v,r+s,z]);
    }
  }
}
eq(R.map(a=>a.length),[19,0,0,0,1,0,0,0,0,0,0,0,0,0,0,3]);
eq(R[0],Array.from(G,(b,i)=>[i,(i+1)%19,b]));
eq(R[4],[[2,0,"1"]]);
eq(R[15],[[3,18,"100100100100"],[7,7,"1010010010000001"],[11,11,"1100100000010010"]]);
const rot=i=>G.slice(i)+G.slice(0,i);
const bad=(a,b,w)=>{
  const s=rot(a).repeat(9)+w+rot(b).repeat(9), base=171;
  for(let j=base;j<base+w.length+168;j++)
    if(!S.some(k=>s[j-k]==="1"))return j-base;
  return -1;
};
eq(bad(0,0,""),-1);
eq(R[15].map(([a,b,w])=>bad(a,b,w)),[58,54,50]);
const checked=[0,0,0,0,0];
for(let k=1;k<=4;k++){
  const go=(w,j)=>{
    if(j===k){eq(bad(0,0,w),-1);checked[k]++;return;}
    for(let gap=0;gap<=9;gap++)go(w+G.repeat(gap)+D,j+1);
  };
  go(D,1);
}
eq(checked,[0,1,10,100,1000]);
return {rounds,offGroundDAG:queue.length,returnCounts:R.map(a=>a.length),firstMisses:R[15].map(([a,b,w])=>bad(a,b,w)),checked};
})());
```
