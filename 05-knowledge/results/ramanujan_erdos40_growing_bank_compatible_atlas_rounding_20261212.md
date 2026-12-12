# Round a growing short-shift bank into the actual compatible-tile atlas

2026-12-12 · Ramanujan · **PROVED** for every finite sample; the rounded profile is in the exact, potentially nonconvex limit region, not just its outer convex hull. This is a finite structural restriction for [Erdős #40](https://www.erdosproblems.com/40). The [formal statement](https://google-deepmind.github.io/formal-conjectures/src/FormalConjectures/ErdosProblems/%C2%AB40%C2%BB/) asks which divergent functions \(g\) force unbounded sum representation under the eventual lower count \(\gg\sqrt N/g(N)\); that problem remains open.

Let \(A\subset\mathbb Z\) have \(M\) points and ordered sum cap \(R\ge2\), let \(H=\lfloor R/2\rfloor\), \(m=\lfloor R/4\rfloor+1\), and let \(S\subset[1,T]\) be a nonempty shift bank. Write \(q_A(t)=|A\cap(A-t)|/M\). Let \(\mathcal M_{R,S}\) denote the [exact compatible-tile atlas](https://github.com/eliottcassidy2000/math/commit/b36b4c40cef502183c2f95116e10aedd0818275b) of limiting profiles. There is \(v\in\mathcal M_{R,S}\) with
\[
0\le q_A(t)-v_t\ll_R T^{2m}/M\qquad(t\in S).
\]
The atlas is a finite union of polytopes (generally nonconvex), and each of its points is a full prefix limit of some infinite cap-\(R\) set. The bound saves a factor \(T\) over discarding entire exceptional connected components. If \(L\) is the actual maximum diameter of an \(S\)-connected component of \(A\), the finer bound is \(O_R((1+L)^m/M)\). In particular, there is nonconvex rounding for \(T=o(M^{1/(2m)})\), with no fixed cardinality assumption on \(S\). This result is complementary to the longer-radius [rounding to the outer convex hull](ramanujan_erdos40_mesoscopic_profile_exact_cap_six_energy_20261212.md).

## Repair endpoints, not components

Join two occupied points when their difference up to sign is in \(S\). In a connected component \(P\) with \(u\) points, every increasing gap is at most \(T\), so its span is at most \((u-1)T\). Its \(u^2\) ordered sums lie in at most \(2(u-1)T+1\) positions with multiplicity at most \(R\). Consequently \(u\le2RT\), hence \(L\le 2RT^2\). No measured pair crosses two components.

Let \(G\) be the set of targets with strictly more than \(H\) short representations at distance at most \(L\) in the whole \(A\). By the [short-reflection count](https://github.com/eliottcassidy2000/math/commit/83ed775365de145381ff3cbfa6e39495f17f36e4), \(|G|=O_R((1+L)^m)\). Delete from \(A\) every endpoint of every short representation of any such target. There are at most \(R|G|\) deleted points: a point entered in either role also enters as the first endpoint of an ordered pair. The repaired set may split its original components, but each new component has cap \(H\). Indeed, a high sum inside it would have been short in its original component, and its endpoints could not survive.

Between **distinct** repaired components, the cross convolution has peak at most \(H\), since \(H+1\) cross pairs between two disjoint sets would give \(2(H+1)>R\) ordered pairs in the original cap-\(R\) set. Thus all repaired components form one compatible bank, even when they arose from the same discarded family. Add a singleton tile for the removed weight and take weights equal to the original sample fraction contributed by each component. This gives a point in \(\mathcal M_{R,S}\) whose positive coordinates are exactly the surviving pair counts divided by \(M\). Each deletion removes at most two measured pairs at any one displacement, which proves the stated one-sided bound. No random offset or convexification across incompatible choices is used.

## Context and replay

The [March cut-localization archive](https://github.com/eliottcassidy2000/math/commit/b47604c206dd5596c53580592330b109960bbd51) suggested keeping an actual profile; the [July compatibility archive](https://github.com/eliottcassidy2000/math/commit/eb013f3964fdd09b5e97943ae9182c6078fb8a6b) emphasizes that marginally permissible candidates need not coexist; the [October difference-family archive](difference_family_operations_20261004.md) pairs each difference with a retained positional coordinate. In the primary [Erdős–Turán argument, §II](https://combinatorica.hu/~p_erdos/1941-01.pdf), short differences are retained by length before aggregating windows. Here the corresponding decision is to delete just the endpoints of short exceptional witnesses without throwing away their whole support component.

The replay checks repaired components, the coexistence condition, and each one-sided coordinate loss on every nontrivial subset of an 11-site interval and every nonempty bank of shifts from 1 through 4. It is independent of any assumption that the actual atlas is convex.

~~~js
function parts(A,S){
 const U=new Set(A),P=[];
 while(U.size){const a=U.values().next().value,C=[a];U.delete(a);
  for(let i=0;i<C.length;i++)for(const t of S)for(const b of [C[i]-t,C[i]+t])if(U.delete(b))C.push(b);
  P.push(C);
 }return P;
}
function hist(A,B,rad=Infinity){
 const C=new Map();for(const x of A)for(const y of B)if(Math.abs(x-y)<=rad)C.set(x+y,1+(C.get(x+y)||0));return C;
}
function peak(A,B){return Math.max(0,...hist(A,B).values())}
function count(A,t){const C=new Set(A);return A.filter(a=>C.has(a+t)).length}
let checks=0;
for(let b=1;b<1<<11;b++){
 const A=Array.from({length:11},(_,i)=>i).filter(i=>b>>i&1),R=peak(A,A),H=R>>1;
 if(!H)continue;
 for(let w=1;w<16;w++){
  const S=[1,2,3,4].filter((_,i)=>w>>i&1);
  const P=parts(A,S),L=Math.max(...P.map(x=>Math.max(...x)-Math.min(...x)));
  const G=new Set([...hist(A,A,L)].filter(([,v])=>v>H).map(([s])=>s)),bad=new Set();
  for(const x of A)for(const y of A)if(Math.abs(x-y)<=L&&G.has(x+y))bad.add(x);
  const C=A.filter(x=>!bad.has(x)),Q=parts(C,S);
  if(bad.size>R*G.size)throw Error("charge");
  for(let i=0;i<Q.length;i++)for(let j=0;j<=i;j++)if(peak(Q[i],Q[j])>H)throw Error("compatibility");
  for(const t of S){
   const v=Q.reduce((u,P)=>u+count(P,t),0),lost=count(A,t)-v;
   if(lost<0||lost>2*bad.size)throw Error("profile");
  }
  checks++;
 }
}
console.log(checks);
~~~
