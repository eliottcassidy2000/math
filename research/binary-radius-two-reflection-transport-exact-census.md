# Reflection transport breaks at radius two: an exact census

Every elementary radius-one rule has [equal populations and one-sided same-row reflection transport](https://github.com/eliottcassidy2000/math/blob/c442345cda54aaca0983014c12dc05923ded1d2d/research/wolfram-all-reflection-pairs-stochastic-transport.md). Radius two is different even if equal populations are required for every finite input.

Among the 2³² binary radius-two truth tables, **85,966,848** conserve the population difference between a rule and its mirror on every finite input. The split is:

| Reflected comparison | Normalized potentials | Truth tables |
|---|---:|---:|
| Identical updates | 1 | 1,048,576 |
| Universally ordered, nonidentical | 4,692 | 68,845,568 |
| Some input makes the cut tallies cross | 1,904 | 16,072,704 |

Counts include both Boolean values at the all-zero neighborhood. In the nonquiescent case these are finite **differences** of cut tallies relative to the common exterior. Requiring quiescent zero halves each truth-table count.

For a small concrete witness, use truth-table integer **9025920** with bit w giving the output on the five-bit neighborhood of numeric value w, left to right. On input ones at 0,1,2,3 the rule gives ones at 0,1,5; its mirror gives −2,2,3. Thus both outputs have mass three but their cut tallies cross.

## Quotient proof and census

Use the directed de Bruijn graph on four-bit words. A five-bit word w is an edge from its four-bit prefix u to its four-bit suffix v. Label it D(w)=f(w)−f(reverse w). If the reflected difference sums to zero on every finite input, every closed walk based at 0000 has weight zero: its successive windows are a padded finite tape. Strong connectivity then gives a unique normalized potential H, with H(0000)=0 and D(w)=H(v)−H(u). To see path independence, append the same return path to any two paths from 0000 to the given vertex. Conversely the potential telescopes and proves conservation.

Reversal reverses edges and negates D, so H composed with reversal is another normalized potential, hence the same one. The graph collapses to ten reversal orbits. Its eight palindromic five-bit words force no constraints, because their prefix and suffix are reversals. Each of the twelve other word pairs supplies one undirected constraint |H(v)−H(u)|≤1. A potential with only nonnegative or only nonpositive values forces the same direction at every cut of every tape, by telescoping. If both signs occur, one tape can contain representatives of both four-bit words (separate them with zeros), hence has both signs among its cut differences. This is a literal orientation quotient, not an analogy based on counts alone.

The replay visits all integral potentials using a breadth-first vertex order, assigning each new height from the intersection of the allowable intervals from its assigned neighbors. At least one already-assigned neighbor exists at every step; the graph is connected, so the traversal exhausts a finite search without any ad hoc height bound. Each palindromic word supplies one free bit. Each zero-gradient nonpalindromic pair supplies one free bit (choose the two equal values), and each nonzero-gradient pair fixes both bits. The table counts therefore weight each potential by 2^(8+number of zero-gradient pairs). This is a comparison of public one-step local rules, not a result about Rule 30 time traces.

## Exact replay

~~~js

function enumerate(){
 const rev=(x,k)=>{let y=0;for(let i=0;i<k;i++)y=2*y+((x>>i)&1);return y;};
 const orb=Array.from({length:16},(_,v)=>Math.min(v,rev(v,4)));
 const V=[...new Set(orb)],E=[];
 for(let w=0;w<32;w++){const z=rev(w,5);if(w<z)E.push([orb[w>>1],orb[w&15]]);}
 const A=new Map(V.map(v=>[v,new Set()]));
 for(const [u,v] of E){A.get(u).add(v);A.get(v).add(u);}
 const q=[0], seen=new Set(q);
 for(let k=0;k<q.length;k++)for(const v of A.get(q[k]))if(!seen.has(v)){seen.add(v);q.push(v);}
 if(q.length!==V.length)throw Error('disconnected');
 const H={0:0}, counts={same:[0,0],ordered:[0,0],cross:[0,0]},example={};
 function all(k){
  if(k===q.length){
   const vals=V.map(v=>H[v]), lo=Math.min(...vals),hi=Math.max(...vals);
   const type=hi===lo?'same':lo<0&&hi>0?'cross':'ordered';
   let free=8;
   for(const [u,v] of E)if(H[u]===H[v])free++;
   counts[type][0]++;counts[type][1]+=2**free;
   if(!example[type]){let f=0;for(let w=0;w<32;w++)if(H[orb[w&15]]>H[orb[w>>1]])f+=2**w;example[type]={H:{...H},f};}
   return;
  }
  let lo=-Infinity,hi=Infinity,v=q[k];for(const u of A.get(v))if(H[u]!==undefined){lo=Math.max(lo,H[u]-1);hi=Math.min(hi,H[u]+1);}
  for(let a=lo;a<=hi;a++){H[v]=a;all(k+1);}delete H[v];
 }
 all(1);return {V,E,counts,example};
}

const R=enumerate();
if(JSON.stringify(R.counts)!=='{"same":[1,1048576],"ordered":[4692,68845568],"cross":[1904,16072704]}')throw Error(JSON.stringify(R));
const F=R.example.cross.f, support=new Set([0,1,2,3]), out=[[],[]];
for(let i=-2;i<=5;i++){
 let w=0,z=0;
 for(let j=-2;j<=2;j++)w=2*w+Number(support.has(i+j));
 for(let j=0;j<5;j++)z=2*z+((w>>j)&1);
 if(Math.floor(F/2**w)%2)out[0].push(i);
 if(Math.floor(F/2**z)%2)out[1].push(i);
}
if(F!==9025920||JSON.stringify(out)!=="[[0,1,5],[-2,2,3]]")throw Error(JSON.stringify(out));
console.log(R.counts,F,out);
~~~
