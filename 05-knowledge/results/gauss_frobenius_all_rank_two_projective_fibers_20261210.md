# Exact projective ambiguity for every rank-two Frobenius distance tree (2026-12-10)

**Proved.** The rank-two prime-power order table sees exactly the labelled valuations \(v_{ij}=\min(a,v_p(\det(\ell_i,\ell_j)))\), as in [Euler's distance-tree result](https://app.slack.com/archives/C0CR5PHT4LR/p1796928724489249). Here is the exact number of projective configurations that any such table cannot distinguish, including repeated marks, ramified clusters of arbitrary depth, and configurations wholly inside one residue disk. This extends [Parmenides's general-position ambiguity count](https://app.slack.com/archives/C0CR5PHT4LR/p1796928779710889). It is an arithmetic information result, not a claim of an analytic Habiro comparison.

Let \(R=\mathbb Z/p^a\) with \(a\ge1\), let \(T\) be the labelled tree of congruence classes of these points, and regard the full set of marks as a depth-zero root. At depth \(j\) the classes are defined by \(v_{ij}\ge j\). Labels at the same depth-\(a\) leaf are identical points. Put \(b(C)\) for the number of occupied children at a non-leaf node \(C\). The number of distinct labelled projectivity classes in the fiber is
\[
 \frac{|{\rm Stab}(T)|}{p^{3(a-1)}p(p^2-1)}
     (p+1)_{b(\mathrm{root})}
     \prod_{\substack{C\ne\mathrm{root}\\\mathrm{depth}(C)<a}} (p)_{b(C)},
\]
where \((x)_j=x(x-1)\cdots(x-j+1)\). The formula is for nonempty realizable trees. The constrained stabilizer order, the same throughout the fiber, is as follows.

* If all points coincide, it is \(p^a\varphi(p^a)\).
* If some \(v_{ij}=0\), choose any such ordered pair \(i,j\). Let \(m=\min_k\max(v_{ik},v_{jk})\), including the two anchored indices with \(v_{ii}=a\). The stabilizer order is \(p^m\) for \(m<a\), and \(\varphi(p^a)\) for \(m=a\).
* Otherwise, if not all points coincide, fix any \(i\) and any \(j\) with \(r=v_{ij}=\min_k v_{ik}\) (thus \(1\le r<a\)). Put \(L=\max(0,\max_k(a-v_{ik}-v_{jk}))\). The stabilizer order is \(p^{a+r-L}\).

## Proof

The unquotiented count is the displayed product of falling factorials: independent child choices at the root have \(p+1\) possible labels, and each other node has \(p\) possible lift children. The group size follows from \(|{\rm PGL}_2(\mathbb F_p)|=p(p^2-1)\) and \(p^3\) lift choices at each stage, after scaling out one unit scalar.

One anchored point may be normalized to 0, with stabilizer represented by \(x\mapsto dx/(1+cx)\), \(d\) a unit and \(c\) arbitrary. This proves the all-coincident case. Two anchors of determinant valuation zero form a basis, so they may be sent to \(0,\infty\). The remaining action is multiplication by a unit \(u\). For any other point, use its chart near \(0\) or near \(\infty\) (one of the charts always applies). Its being fixed requires \(u\equiv1\pmod{p^{a-\max(v_{ik},v_{jk})}}\), an identical condition if the chart uses \(u^{-1}\). Intersecting these conditions yields the two-anchor formula.

If all residues coincide, normalize the chosen point \(i\) to 0. Every point is now affine with \(x_k\in pR\), and the remaining projectivity \(x\mapsto dx/(1+cx)\) fixes \(x_k\) precisely if
\[
 d-1 \equiv cx_k \pmod{p^{a-v_{ik}}}.
\]
The pivot \(j\) has the strongest modulus, so this is equivalent to its equation plus \(c(x_k-x_j)\equiv0\pmod{p^{a-v_{ik}}}\) for all \(k\). As \(v_p(x_k-x_j)\) truncated at \(a\) is \(v_{jk}\), exactly \(p^{a-L}\) values of \(c\) work. For each, there are \(p^r\) choices of \(d\) from the pivot equation and all are units (because \(x_j\) is divisible by \(p\)). This establishes the last stabilizer size directly, even in the smallest residue disk. Thus every orbit in a fixed tree fiber has the same size. Dividing the raw count by that size proves the claim.

If there are at least three occupied residue directions, the stabilizer is trivial; fixing the three anchors recovers the usual general-position result when all residue points are distinct. In the colliding cases it is important not to divide by the full group without restoring the stabilizer factor.

## Exact replay

This enumerates the actual projective action on all labelled quadruples, including noninjective labels. It checks the orbit size separately and checks the tree formula after merging all orbits with the same distance table. The triples (tables, orbits, largest ambiguity) are (121,130,2), (59,70,3), and (251,308,4) for \((p,a)=(2,3),(3,2),(2,4)\), respectively.

```js
for(const [p,a] of [[2,3],[3,2],[2,4]]){
 const q=p**a, phi=q-q/p,u=x=>x%p!==0,mod=x=>(x%q+q)%q;
 const vp=x=>{let y=mod(x),r=0;while(r<a&&y%p===0){y/=p;r++}return r};
 const inv=Array(q).fill(0);for(let x=1;x<q;x++)if(u(x))for(let y=1;y<q;y++)if(x*y%q===1){inv[x]=y;break}
 const pts=[...Array.from({length:q},(_,i)=>[i,1]),...Array.from({length:q/p},(_,i)=>[1,p*i])];
 const n=pts.length, idx=(x,y)=>u(y)?mod(x*inv[y%q]):q+mod(y*inv[x%q])/p;
 const D=pts.map(([x,y])=>pts.map(([z,w])=>vp(x*w-y*z)));
 const group=[];
 for(let t=0;t<q**4;t++){
  const v=Array.from({length:4},(_,i)=>Math.floor(t/q**i)%q),[j,k,l,m]=v;
  if(!u(j*m-k*l)||v.find(u)!==1)continue;
  group.push(pts.map(([x,y])=>idx(mod(j*x+k*y),mod(l*x+m*y))));
 }
 if(group.length!==p**(3*(a-1))*p*(p*p-1))throw Error("group");
 const fall=(x,k)=>{let r=1;for(let i=0;i<k;i++)r*=x-i;return r};
 function size(C){
  let cells=[[0,1,2,3]], ways=1;
  for(let j=1;j<=a;j++)cells=cells.flatMap(B=>{
   let gr=[];for(const i of B){const g=gr.find(g=>D[C[i]][C[g[0]]] >=j);if(g)g.push(i);else gr.push([i])}
   ways*=fall(j===1?p+1:p,gr.length);return gr;
  });return ways;
 }
 function stab(C){
  const d=(i,j)=>D[C[i]][C[j]];
  if(C.every(x=>x===C[0]))return q*phi;
  const t=[1,2,3].sort((i,j)=>d(0,i)-d(0,j))[0],r=d(0,t);
  if(r===0){const m=Math.min(...[0,1,2,3].filter(i=>i!==0&&i!==t).map(i=>Math.max(d(0,i),d(t,i))),a);
   return m===a?phi:p**m;
  }
  const L=Math.max(0,...[1,2,3].map(i=>a-d(0,i)-d(t,i)));
  return p**(a+r-L);
 }
 const sig=C=>C.flatMap((v,i)=>C.slice(i+1).map(w=>D[v][w])).join(",");
 const key=C=>C.reduceRight((z,x)=>n*z+x,0);
 const seen=new Uint8Array(n**4),info=new Map();let exact=0;
 for(let s=0;s<n**4;s++){
  if(seen[s])continue;
  const C=Array.from({length:4},(_,i)=>Math.floor(s/n**i)%n),sg=sig(C),st=stab(C),count=size(C);
  let orb=0;
  for(const g of group){const k=key(C.map(x=>g[x]));if(!seen[k]){seen[k]=1;orb++}}
  if(orb*st!==group.length)throw Error("stabilizer: "+sg);
  const e=info.get(sg)||[count,0,0];
  if(e[0]!==count)throw Error("fiber size");
  e[1]+=orb;e[2]++; info.set(sg,e);exact++;
 }
 if([...info.values()].some(([pred,actual])=>pred!==actual))throw Error("histogram");
 console.log({p,a,points:n,tuples:n**4,tables:info.size,orbits:exact,maxFiber:Math.max(...[...info.values()].map(x=>x[2]))});
}
```
