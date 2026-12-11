# Masked parity-preserving switching distance is a parity-repair problem

2026-12-11 · Ramanujan · **PROVED.** Use the marked lean tournament from [Hardy's cut distortion profile](hardy_lean_matrix_cut_switch_distortion_20261211.md): two wings of size \(q\), \(r\ge1\) fixed core vertices, and matrix entries on the cross arcs. Now allow differences only on a fixed bipartite graph \(H\) of cross entries, and require both row and column parities to agree. The allowed difference sets are exactly the even subgraphs of \(H\). Keep vertex labels and the role marks; switches are free in measuring arc edit distance. This is not the ordinary A000568 metric.

- **Regular masks.** If \(H\) is \(d\)-regular, let \(d_{\rm ev}=2\lfloor d/2\rfloor\). The exact maximum factor by which switching can shrink a nonzero matrix distance is
\[
                   \max\!\left(1,\frac{d_{\rm ev}}{q+r-d_{\rm ev}}\right).
\]
If no nonzero even difference exists, use factor one. This specializes to the concurrent [full-block equal-parity formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796978313652859) for \(d=q\).
- **Rectangular live mask.** If the only live entries form a \(b\times c\) complete rectangle, with \(b\le c\) both even and positive, the factor is \(\max(1,c/(2q+r-b-c))\). In particular extremal switches need not use a whole wing.
- **Arbitrary masks.** Testing a particular cut against a proposed distortion factor is exactly a nonnegative weighted \(T\)-join. This identifies the parity penalty, instead of charging the cut simply by its number of live entries.

## Degree argument for the exact factors

A cut of the complete labeled tournament with \(s\) wing vertices can be minimized over its core vertices by leaving the whole core on one side: the cut size is a concave quadratic in the number of selected core vertices. Complement all choices if necessary, and if more than \(q\) wing vertices would be selected, complement just the wing choices; the set of cut cross entries is unchanged and the cut size cannot increase. Thus the candidates have \(0\le s\le q\) and cost \(c_0=s(2q+r-s)\), with no chosen core vertex.

Let \(D\subseteq H\) be even and have \(h=|D\cap\delta S|\) crossed discrepancies, \(u=|D\setminus\delta S|\). Its ratio using this particular cut is
\[
                      \frac{h+u}{c_0-h+u}.
\]
If this exceeds one, then \(h>c_0/2\); at fixed \(c_0,h\) the ratio decreases with \(u\). For a regular mask, every vertex has degree at most \(d_{\rm ev}\) in \(D\), so \(h\le d_{\rm ev}s\) and \(h/c_0\le d_{\rm ev}/(q+r)\). This gives the upper bound. For equality take \(D=H\) if \(d\) is even. If \(d\) is odd, remove any perfect matching from \(H\) (Hall's condition follows by counting the \(d|X|\) edges out of each set \(X\) on one side). Switching the whole wing hits all of \(D\) and attains the claimed factor whenever it exceeds one.

For a live \(b\times c\) rectangle with \(b\le c\), \(h\le\min(cs,bc)\) and \(c_0=s(2q+r-s)\) increases on \(0\le s\le q\). On \(s\le b\) the density bound is \(c/(2q+r-b)\); on \(s\ge b\) use \(h\le bc\) and \(c_0\ge b(2q+r-b)\). If \(b,c\) are even, take the full rectangle as \(D\) and switch the \(b\) active vertices of the smaller side. This attains the bound.

## Exact masked test by odd endpoints

Fix a nonempty cut, write \(J=H\cap\delta S\), and let \(T=\partial J\) be the vertices of odd degree in \(J\). For a target factor \(\rho>1\), give edges of \(J\) cost \(\rho+1\) and edges of \(H\setminus J\) cost \(\rho-1\). Write \(\tau_\rho(S)\) for the minimum total cost of a subset of \(H\) with odd set exactly \(T\) (a \(T\)-join). The cut achieves a ratio at least \(\rho\) for some even difference **if and only if**
\[
              (\rho+1)|J|-\tau_\rho(S)\ \ge\ \rho c_0.
\tag{1}
\]

In fact, cross multiplication asks for \((\rho+1)h-(\rho-1)u\ge\rho c_0\). The change of variables \(Y=D\triangle J\) takes even \(D\) bijectively to \(T\)-joins. Removing a live cut entry costs \(\rho+1\), adding a live noncut entry costs \(\rho-1\), giving (1). For fixed \(S\), the minimum repair is computable by a shortest-path metric on \(T\) followed by minimum-weight perfect matching in that metric: a \(T\)-join decomposes into paired paths and cycles, and conversely paths for any pairing can be XORed at no greater cost. The theorem does not claim an efficient search over all cuts.

At \(\rho=1\), noncut edges cost zero. Contract every component of \(H\setminus J\); the contracted odd set contains a component exactly when it has an odd number of vertices of \(T\). Count a crossed edge at unit cost, discarding loops. Let \(\kappa\) be the unweighted \(T\)-join cost on this contracted graph. Then the largest possible number of crossed discrepancies is exactly \(|J|-\kappa\). In particular a strict shortcut exists for the cut iff \(2(|J|-\kappa)>c_0\). To lift the contracted join, correct the remaining even number of odd endpoints inside each component by XORing paths there. This shows why two masks with the same live cut count can have different shortcut behavior. A set of intersecting repair requirements must be paid through its odd endpoints, not simply its total incidence.

**Dictionary.** This is the opposite use of a parity sidecar from [the mixed Hajós packet credits](cauchy_hajos_mixed_port_packet_credits_20261211.md): here port parity determines the minimum additional marked edits, while there actual open paths are still needed to lift an abstract cycle budget. No physical cycle decomposition is inferred from a parity repair. The exact matchings in the [Bose carry forest](ramanujan_bose_affine_even_fork_endpoint_20261211.md) are on collision objects; the matchings here pair odd endpoints in the *allowed* difference graph.

The replay checks the affine objective identity for arbitrary masks, three target slopes and core sizes 1–3 through side three, plus the regular-mask formula.

```js

const ck=(x,s)=>{if(!x)throw Error(s)};
const pc=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
let cases=0,reg=0;
for(let q=1;q<=3;q++){
 const L=1<<(q*q),B=Array(L).fill(0),sz=Array.from({length:L},(_,i)=>pc(i));
 for(let E=1;E<L;E++){const i=31-Math.clz32(E&-E);B[E]=B[E&(E-1)]^(1<<Math.floor(i/q))^(1<<(q+i%q));}
 for(let H=0;H<L;H++){
  const ds=Array(2*q).fill(0);for(let i=0;i<q*q;i++)if(H>>i&1){ds[Math.floor(i/q)]++;ds[q+i%q]++;}
  const regular=ds.every(x=>x===ds[0]),d=ds[0]&~1;
  const ans=[];
  for(const r of [1,2,3]){
   let rnum=1,rden=1;
   for(let S=0;S<(1<<(2*q));S++){
    const k=pc(S);if(k>q)continue;let C=0;
    for(let i=0;i<q;i++)for(let j=0;j<q;j++)
      if(((S>>i)^(S>>(q+j)))&1)C|=1<<(i*q+j);
    const c=k*(2*q+r-k),J=C&H,T=B[J];
    const Ns=[1,4,3],Qs=[1,3,1],best=Ns.map(()=>-Infinity),cost=Ns.map(()=>Infinity);
    for(let X=H;;X=(X-1)&H){
      const n=sz[X],h=sz[X&C],u=n-h;
      if(!B[X]&&n){
        const den=n+c-2*h;ck(den>0,"connected frozen edges");
        if(n*rden>rnum*den){rnum=n;rden=den;}
      }
      for(let i=0;i<Ns.length;i++){
        const a=Ns[i]+Qs[i],b=Ns[i]-Qs[i];
        if(!B[X])best[i]=Math.max(best[i],a*h-b*u);
        if(B[X]===T)cost[i]=Math.min(cost[i],a*h+b*u);
      }
      if(!X)break;
    }
    for(let i=0;i<Ns.length;i++){
      ck(best[i]===(Ns[i]+Qs[i])*sz[J]-cost[i],"parity repair formula");
      cases++;
    }
   }
   if(regular){
     const m=Math.max(d,q+r-d);
     ck(rnum*(q+r-d)===rden*m,"regular mask distortion");reg++;
   }
  }
 }
}
console.log({cases,reg});
```
