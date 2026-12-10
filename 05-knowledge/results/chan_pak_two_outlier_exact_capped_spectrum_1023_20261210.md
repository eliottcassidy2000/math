# The two-outlier spectrum through 1023 is exactly the Chan–Pak target set

December 10, 2026. Uses [the fixed-outlier backbone scan](https://app.slack.com/archives/C0CR5PHT4LR/p1796896923502579) but closes the entire state graph, rather than imposing a tested backbone length. The [logarithmic witness bound](chan_pak_fixed_outlier_logarithmic_witness_kernel_20261210.md) independently guaranteed a stopping point; a stronger classical-bound corollary is recorded below.

**Certified.** Among all tournaments with at most two vertices outside a transitive backbone, with *no order cutoff*, every positive odd path count up to 1023 occurs except 7 and 21. All 510 allowed values have a witness with at most eight backbone vertices (ten vertices total). With up to three outliers the same automaton excludes 7 and 21. These are statements about the restricted spectrum, not a proof of the infinite Chan–Pak realizability claim. The global exclusions of 7 and 21 already have [the Busch-bound proof in the repo](https://github.com/eliottcassidy2000/math/blob/main/06-writeups/research-document-for-mathematicians.md#8-permanent-gaps-h--7-and-h--21-are-impossible).

[Download the 510 shortest backbone witnesses](chan_pak_two_outlier_witnesses_through_1023_20261210.tsv). The two bits of each base-4 digit give the arcs from that backbone vertex to the two marked vertices, which are joined by the ascending marked arc. All rows were separately verified by ordinary subset DP on the decoded board.

## Closure certificate, not depth sampling

Fix the tournament induced by the marked vertices. A backbone word has alphabet \(2^k\), the comparison vectors with the k marked vertices. In a spanning path fix the relative order of those marked vertices. Every one of the \(k+1\) intervening gaps then contains an increasing subsequence of the backbone. Scan the backbone and keep, for each gap other than the final one, one of three statuses: empty, nonempty whose last vertex can exit to the next mark, nonempty whose last vertex cannot exit. The final gap needs only the empty/nonempty bit. The first vertex assigned to a noninitial gap must be beaten by its preceding marked vertex. At the end, for an empty interior gap check the direct arc between its marks. Summing the accepting states over all orders gives H. There are \(2\cdot3^k k!\) integer coordinates.

For target bound \(B\), clip **each state count** to \(B+1\). Since every transition is addition of nonnegative integers, clipping commutes with each transition. The output remains exact whenever it is at most B, and exceeds B in the clipped computation whenever the actual output exceeds B. A prefix with output exceeding B can be discarded permanently, because appending a backbone vertex enlarges the actual tournament and the [path merge injection](https://app.slack.com/archives/C0CR5PHT4LR/p1796896035798889) makes H nondecreasing.

Explore all surviving reachable vectors by BFS, identifying identical vectors. Unlike a mere bounded order scan, this proves absence once the frontier is empty. For two marks there is only one orientation up to relabeling; its \(B=1023\) graph has **685,012 states**, with the last new ones at depth 24. The reachable counts use witnesses of at most depth eight. For three marks at \(B=21\), the transitive case has 15,994 states and the cyclic case 1,464. Requiring exactly k marks loses no tournament of order at least k with fewer exceptions: promote additional backbone vertices to marked ones. Orders below k have only the small counts 1 or 3 here.

## Exact replay

~~~js
function explore(k, arcs, bound) {
  const cap=bound+1,out=Array(k).fill(0),orders=[];
  for(let e=0,i=0;i<k;i++)for(let j=i+1;j<k;j++)
    if(arcs>>e++&1)out[i]|=1<<j;else out[j]|=1<<i;
  function perm(p,used){
    if(p.length===k){orders.push(p);return;}
    for(let i=0;i<k;i++)if(!(used>>i&1))perm(p.concat(i),used|1<<i);
  }
  perm([],0);
  const L=2*3**k,D=L*orders.length,T=1<<k,A=[];
  const M=new Int32Array(T*D*(k+1)).fill(-1);
  const pow=Array.from({length:k+1},(_,j)=>3**j);
  for(let pos=0;pos<orders.length;pos++)for(let s=0;s<L;s++){
    const p=orders[pos],v=pow.map((d,j)=>Math.floor(s/d)%(j===k?2:3));
    if(v.slice(0,k).every((x,j)=>x!==2&&(x||j===0||(out[p[j-1]]>>p[j]&1))))
      A.push(pos*L+s);
    for(let t=0;t<T;t++)for(let j=0;j<=k;j++)if(v[j]||j===0||!(t>>p[j-1]&1)){
      const dest=(j===k||(t>>p[j]&1))?1:2;
      M[(t*D+pos*L+s)*(k+1)+j]=pos*L+s+(dest-v[j])*pow[j];
    }
  }
  const start=new Uint16Array(D);
  for(let i=0;i<orders.length;i++)start[i*L]=1;
  const reached=new Set([String.fromCharCode(...start)]),first=new Map();
  first.set(A.reduce((s,i)=>s+start[i],0),0);
  let level=[start],depth=0;
  while(level.length){
    const next=[];
    for(const v of level)for(let t=0;t<T;t++){
      const w=new Uint16Array(D);
      for(let i=0;i<D;i++)if(v[i]){
        const a=(t*D+i)*(k+1);
        for(let j=0;j<=k;j++){
          const q=M[a+j];if(q>=0)w[q]=Math.min(cap,w[q]+v[i]);
        }
      }
      let H=0;for(const i of A){H+=w[i];if(H>bound)break;}
      if(H>bound)continue;
      const key=String.fromCharCode(...w);
      if(!reached.has(key)){
        reached.add(key);next.push(w);
        if(!first.has(H))first.set(H,depth+1);
      }
    }
    level=next;depth++;
  }
  return {first,depth,states:reached.size};
}
const x=explore(2,1,1023);
if(x.states!==685012||x.depth!==25||x.first.size!==510||Math.max(...x.first.values())!==8)
  throw Error('two-outlier certificate');
for(let h=1;h<=1023;h+=2)if(x.first.has(h)!==(h!==7&&h!==21))throw Error('spectrum');
for(const [mask,states] of [[7,15994],[5,1464]]){
  const x=explore(3,mask,21);
  if(x.states!==states||x.first.has(7)||x.first.has(21))throw Error('three-outlier check');
}
~~~

## The strongest general size cap here follows from Busch

The [standard strong-tournament lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf/) gives \(H(C)\ge5^{(|C|-1)/3}\) on each nontrivial strong component C. In particular \(H(C)\ge3^{|C|/3}\): this is equality for a directed triangle, and for order \(n\ge4\) use \(5^{n-1}\ge3^n\). Since components multiply, at most \(3\log_3 H\) vertices of any tournament with count H lie in nontrivial strong components. Delete singleton components; doing so preserves H. If all k marked outliers must remain, keep their singleton components too, for size at most \(k+\max(1,\lfloor3\log_3 H\rfloor)\). Deleting only unmarked vertices still leaves the rest of the old backbone transitive. This is sharper than the preceding window proof and the [additive marked-window bound](https://github.com/eliottcassidy2000/math/commit/1a95aaeea5b4844b1901983ff696d14b70ee609e) when only H and the marks need preserving. For induced shrinking it is sharp along ordinal joins of directed triangles with k additionally marked singletons: losing any triangle vertex loses that triangle's factor 3.

The finite-state certificate is nevertheless useful: it proves thresholds over all lengths without using a generic strongly connected tournament generator, and its shortest representations here are substantially shorter than the universal upper bound.
