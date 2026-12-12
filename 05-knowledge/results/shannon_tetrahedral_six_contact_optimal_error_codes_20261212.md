# Optimal robust tetrahedral contact codes for ternary phases

Four physical contact patterns yield six alternating pair readings, the six edges of a tetrahedron. [Euler's inherited-parity gluing](https://app.slack.com/archives/C0CR5PHT4LR/p1797066855571209) permits any rank-two alternating signature for each ternary Gallai phase, even across nested nodes. This makes the six reads into a short error-correcting code with a constraint stronger than an arbitrary binary linear code: *each phase generator* must have alternating rank at most two.

The exact maximum number of independent ternary phases, with all six pair readings and minimum Hamming distance at least \(D\), is

| Required distance \(D\) | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| Maximum ternary phases | 6 | 5 | 3 | 2 | 1 | 0 |

In particular the ordinary tetrahedral cut space reads **three phases with correction of one wrong edge**, or any two erased edges. Two balanced cuts read two phases while correcting one wrong and one erased edge together. A fifth-arity phase can realize the all-six repetition word (rank four) that a single ternary phase cannot.

## Construction

Write \(e_i\) for the four contact coordinates. A cut with shore indicator \(a\) is \(a\wedge\mathbf1\), so every cut has alternating rank at most two. A pair of adjacent edges also has rank at most two (e.g. \(ij+ik=e_i\wedge(e_j+e_k)\)). These are literal matrix signatures, not an identification of arbitrary codewords with a single ternary branch: higher rank may occur in sums of different phases.

* \(D=1\): the six individual edges.
* \(D=2\): list the edges in the order \(12,13,14,24,23,34\) and use sums of consecutive pairs. These five generators span the even-weight subspace; each uses adjacent edges.
* \(D=3\): use the three stars at vertices 1, 2, 3. Their span is the cut space: its nonzero cuts have weights 3 or 4.
* \(D=4\): use the cuts of \(\{1,2\}\) and \(\{1,3\}\). The third nonzero word is the cut of \(\{2,3\}\); all three have weight 4.
* \(D=5\): use \(K_4\) minus one edge. Its alternating Pfaffian vanishes over \(\mathbb F_2\) (two perfect matchings), so the nonzero signature has rank two.
* \(D=6\): the only possible nonzero word is all six edges. Its Pfaffian is one (three perfect matchings), hence rank four. It is impossible as a ternary generator and becomes available at an odd five-child node by the rank-four gluing law.

A rank-two generator \(a\wedge b\) is implemented while preserving any inherited total \(z\): give the three children contact parity vectors \(z+a,z+b,z+a+b\). Their sum is \(z\), and the sum of all three pairwise wedges is \(a\wedge b\). This is why each generator is independently realizable even when some phases are ancestors of others. Opposite contacts are not duplicates; the observations are their alternating pair sketches. For \(r\) contacts the same cut-space construction gives \(r-1\) phases and distance \(r-1\), since every nonzero cut has at least \(r-1\) edges.

## Sharpness

Distance 2 forbids a full-dimensional length-six code. Distance 3 gives the radius-one Hamming bound \(7\cdot2^q\le64\), hence \(q\le3\). For \(D>3\), compare the sum of distances over unordered pairs of codewords: for \(M\) words it is at most \(6M^2/4\), so \(M\le 2D/(2D-6)\). This gives \(q\le2\) at distance 4 and \(q\le1\) at distance 5. Distance 6 is the rank obstruction above. As usual, distance \(D\) permits \(e\) errors and \(s\) erasures whenever \(2e+s<D\).

The replay checks dimensions, distances, matrices and all inherited sums for 272 ternary placements.

```js

const E=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)E.push([i,j]);
const edge=(i,j)=>1<<E.findIndex(([u,v])=>u===Math.min(i,j)&&v===Math.max(i,j));
const cut=m=>E.reduce((s,[i,j],k)=>s+((((m>>i)^(m>>j))&1)<<k),0);
const wedge=(a,b)=>E.reduce((s,[i,j],k)=>s+(((((a>>i)&(b>>j))^((a>>j)&(b>>i)))&1)<<k),0);
const pop=x=>{let c=0;while(x){x&=x-1;c++;}return c;};
const chain=[[0,1],[0,2],[0,3],[1,3],[1,2],[2,3]].map(e=>edge(...e));
const codes=[E.map(e=>edge(...e)),chain.slice(1).map((x,i)=>x^chain[i]),[1,2,4].map(cut),[3,5].map(cut),[63^edge(0,1)]];
let checks=0;
for(const [i,G] of codes.entries()){
 let C=[0];
 for(const g of G){
  let a=0,b=0;
  for(let x=0;x<16;x++)for(let y=0;y<16;y++)if(wedge(x,y)===g){a=x;b=y;}
  if(!a||!b)throw Error("rank two");
  for(let z=0;z<16;z++){
   const v=z^a,w=z^b,u=z^a^b;
   if((v^w^u)!==z||(wedge(v,w)^wedge(v,u)^wedge(w,u))!==g)throw Error("gluing");
   checks++;
  }
  C=C.concat(C.map(x=>x^g));
 }
 if(new Set(C).size!==C.length||Math.min(...C.slice(1).map(pop))!==i+1)throw Error("code");
}
if([...[...Array(16).keys()].flatMap(a=>[...Array(16).keys()].map(b=>wedge(a,b)))].includes(63))throw Error("rank of K4");
console.log(checks);
```
