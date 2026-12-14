# Exact triangle certificate size for every transcript in a known tournament cut class

**PROVED.** Fix a labeled tournament cut-switching class and normalize one marked vertex to a source in its reference representative. Let D be the core tournament on the other \(m=n-1\) vertices. A real query asks whether one triangle containing the marked vertex is cyclic in the unknown switch. The certificate problem is to force all labeled induced path counts on a specified complete answer transcript; it is not the minimax cost of discovering the transcript from scratch.

Let \(S,T\) be the one and zero sites of any cut representing that transcript. The positive-flag graph is the bipartite graph of core arcs \(S\to T\), and let \(\nu\) be its maximum matching size. Let \(S_f\) be the closure of its tails under forward reachability in \(D[S]\), and \(T_f\) the closure of its heads under backward reachability in \(D[T]\). Let \(U=V(D)\setminus(S_f\cup T_f)\); if nonempty, let \(r(U)\) count its nontrivial strong components. The exact certificate size is
\[
 |S_f|+|T_f|-\nu+\begin{cases}|U|-1+r(U),&U\ne\varnothing,\\0,&U=\varnothing.\end{cases}
\]
All ingredients are transcript invariants: the full positives determine the pinned vertices by zero implications, and every free-free flag is zero. This extends the [zero-transcript formula](https://github.com/eliottcassidy2000/math/commit/8a2fd78cf1e045dd544b204d8ccf54fabadf4db6) and uses the [anchored trace-to-path theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/eb3d51aa0800bc0c31a0fe58003636b401962133). Fixing the triangle flags fixes the integer anchored traces (the exact registration parity was already fixed by the cut class), so it fixes all induced path counts. Conversely a changed flag changes the path count of its own three-vertex set from one to three or back.

## Why there are two independent bills

For a reference core arc \(i\to j\), the triangle is cyclic exactly when \((x_i,x_j)=(1,0)\). A positive probe pins its two endpoints; a zero probe gives \(x_i\le x_j\). In any such Horn system the forced ones are reached forward from positive tails and the forced zeros backward from positive heads. This is exact: setting just the forward closure to one gives the least solution, while setting the complement of the backward closure to one gives the greatest solution. Since the probe answers came from a cut, these closures do not conflict. Thus a full certificate must recover all the true pins. Propagation of a one never leaves S, and backward propagation of a zero never leaves T, so pinning cannot use intermediate free vertices.

The SCC condensation of each of \(D[S]\) and \(D[T]\) is linearly ordered. Hence \(S_f\) is a suffix of components of \(D[S]\), and \(T_f\) a prefix of components of \(D[T]\). No free one is a positive tail and no free zero a positive head. It follows that every free site sends arcs to every pinned one and receives arcs from every pinned zero. Once the pins are known, all mixed pinned/free implications are automatic. Among free sites only zero queries are relevant, and they must preserve the reachability of \(D[U]\): absent a required implication's reachability, taking its queried forward closure as the free ones gives a different flag and still respects every pin. Camion's directed Hamilton cycle in each nontrivial strong component and one joining edge between consecutive components give exactly \(|U|-1+r(U)\) probes, as in the cited zero case.

Now suppose s chosen positive probes have a distinct tails and b distinct heads. To pin all the sites, at least \(|S_f|-a\) further zero arcs must propagate ones, and at least \(|T_f|-b\) must propagate zeros. These two sorts of arcs are disjoint. The chosen bipartite positive graph has at least \(a+b-s\) nonempty connected components, and selecting one edge per component is a matching; therefore \(a+b-s\le\nu\). This proves the lower bound for pinning.

For equality choose a maximum matching that touches the earliest SCC of \(S_f\) at a tail and the latest SCC of \(T_f\) at a head. Both contain endpoints of some positive edges. Start with any maximum matching. To cover a designated unmatched left endpoint, swap into the matching an incident edge in place of the edge covering its right neighbor (the neighbor cannot be unmatched). This preserves the right matched set. Do the analogous operation for a designated right endpoint, preserving the left matched set. Hence both demands can be met. The resulting \(\nu\) probes pin \(\nu\) sites on each side; a forward rooted forest and a backward rooted forest propagate to all remaining sites at exactly one edge per additional pin. Combining those forests with the free reachability certificate attains the formula. The case of no positives is just the zero certificate. Adaptivity cannot lower the cost of a completed certificate on any transcript.

## Worst transcript on the constant-parity stratum

At order \(n=4k\) the normalized source has odd outdegree and the reference has uniform odd outdegree parity. All free sites have the same number \(|S_f|\) of outgoing arcs to pinned sites, so the free tournament also has uniform outdegree parity. For any tournament with uniform outdegree parity and r nontrivial SCCs, its size is at least \(4r-1\): successive triangle SCCs require an odd-sized intervening component, by the parity of their suffix sizes, while larger SCCs cost at least four with an extra vertex whenever their size is odd. If the transcript has positives, there are at least two pins and \(\nu\ge1\); thus nonempty U gives cost at most \(n+k-4\). If U is empty the bound is \(n-2\), no larger for \(k\ge2\). For \(k=1\) the only possible normalized core is a directed triangle, and every nonzero transcript needs one probe.

The bound \(n+k-4\) is attained for nonzero transcripts. Use one pinned one \(s\), one pinned zero \(t\), and an even-outdegree free tournament U of size \(4k-3\) with \(k-1\) nontrivial SCCs. For \(k>1\), take \(k-1\) triangles separated by singletons, append one singleton at the end to flip the old parities, and prepend one singleton at the start; for \(k=1\) use a single vertex. Put \(t\to U\to s\to t\) uniformly and give all of U the zero bit. The source-normalized core has all outdegrees odd, and the only positive is \(s\to t\). The formula gives equality. Thus the overall worst certificate remains the zero transcript's \(n-2+k\); the worst *nonzero* transcript costs exactly two fewer. These are certificate sizes, not a search strategy.

## Exact replay

Exhaustively verifies every probe subset against every possible alternative transcript through four core vertices, and also checks 32 five-core orientations. Singleton cores are included.
~~~js

const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
function model(m,E,x){
 let S=0,T=0;const P=E.filter(([a,b])=>(x>>a&1)&&!(x>>b&1));
 for(const [a,b] of P){S|=1<<a;T|=1<<b;}
 let old;
 do{old=[S,T];for(const [a,b] of E){
  if((x>>a&1)&&(x>>b&1)&&(S>>a&1))S|=1<<b;
  if(!(x>>a&1)&&!(x>>b&1)&&(T>>b&1))T|=1<<a;
 }}while(old[0]!==S||old[1]!==T);
 const U=((1<<m)-1)^(S|T),H=Array.from({length:m},(_,i)=>1<<i);
 for(const [a,b] of E)if((U>>a&1)&&(U>>b&1))H[a]|=1<<b;
 for(let b=0;b<m;b++)for(let a=0;a<m;a++)if(H[a]>>b&1)H[a]|=H[b];
 let r=0,seen=0;
 for(let a=0;a<m;a++)if((U>>a&1)&&!(seen>>a&1)){
  let k=0;for(let b=0;b<m;b++)if((H[a]>>b&1)&&(H[b]>>a&1)){seen|=1<<b;k++;}
  if(k>1)r++;
 }
 function match(i,L,R){if(i===P.length)return 0;const [a,b]=P[i];const z=match(i+1,L,R);
  return (L>>a&1)||(R>>b&1)?z:Math.max(z,1+match(i+1,L|1<<a,R|1<<b));}
 return pc(S|T)-match(0,0,0)+(U?pc(U)-1+r:0);
}
function check(m,mask){
 let j=0,E=[];for(let a=0;a<m;a++)for(let b=a+1;b<m;b++)E.push(mask>>j++&1?[a,b]:[b,a]);
 const T=Array.from({length:1<<m},(_,x)=>E.reduce((s,[a,b],i)=>s|(((x>>a&1)&&!(x>>b&1))<<i),0));
 for(let x=0;x<T.length;x++){
  const D=[...new Set(T.map(y=>T[x]^y).filter(Boolean))],pred=model(m,E,x);
  let best=E.length;
  for(let k=0;k<1<<E.length;k++)if(pc(k)<best&&D.every(d=>d&k))best=pc(k);
  if(best!==pred)throw Error([m,mask,x,best,pred]);
 }
}
let checks=0;
for(let m=1;m<=4;m++)for(let mask=0;mask<1<<(m*(m-1)/2);mask++){
 check(m,mask);checks+=1<<m;
}
for(let k=0;k<32;k++){check(5,(61*k+47)%1024);checks+=32;}
if(checks!==2122)throw Error(checks);

~~~
