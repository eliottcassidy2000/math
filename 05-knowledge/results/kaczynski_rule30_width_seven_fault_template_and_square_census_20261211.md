# Width-seven Rule 30 fault banks: a nested test and exact square census

2026-12-11. Builds on [Hadamard's width-six optimum](hadamard_rule30_width_six_optimal_fault_bank_20261211.md). This certifies one physical multiplicity template, not all possible distance-four banks.

The width-w template reads four copies of the first w−2 inward sites, two copies of the last two right-window sites, and three off-window bits. For w=7 no such bank exists at any odd time 1 through 1201 (601 exact tested clocks). The observed width-six solution at 453 is highly structured: 11 of its 16 right-window squares have exactly one parity fringe, and five have exactly two. The complete one-square census and the nesting rule below give necessary conditions for larger widths and a precise independent-column baseline.

## The eight local masks and the exact baseline

A fringe bit on a right-window square of four records assigns four arbitrary bits. Its failure mask on the four square edges has even cardinality, since the number of changes around a closed cycle is even. Conversely every even failure mask is realizable with exactly two assignments (global complement accounts for the factor two). The eight masks are the empty mask, six two-edge masks, and the full mask. The empty one is precisely a parity/XOR or its complement.

Three fringe columns work on this square iff their failure masks are pairwise disjoint. There are exactly 40 ordered local mask triples: 1 with all empty; 3 with one full; 18 with one two-edge mask and two empty; and 18 with two complementary two-edge masks and one empty. Hence for three independent uniform random bits per record, the exact probability a given triple works for the whole width-w table is (5/64)^(2^(w−2)). This is a null model, not a claim that physical Rule 30 columns are random. It quantifies the departure required of the physical success at width six. In any successful physical triple every square requires an XOR occurrence; one XOR forces the other two masks to be complementary two-edge masks. Thus a cheap necessary cover test is that their XOR-support sets jointly cover all low-rim contexts.

The test nests in width: restrict a width-(w+1) input to seeds with least significant bit zero. Rule 30 in the inward coordinates commutes with left shifts, so this restricts to a shifted copy of the width-w code. Delete the initial fixed bit and shift all read indices down by one. The postulated distance-four bank restricts to the identical multiplicity template at width w. Thus every future width-seven search can first check the smaller width quickly, and the present negative interval propagates to all wider boards for the same template. It does not rule out other distributions of reads.

## Reproducible width-seven census

```js
const w=7,N=128,lo=32,T=1201,rows=Array.from({length:N},(_,i)=>BigInt(i));
const pairs=[];for(let x=0;x<lo;x++)for(const [a,b] of [[0,1],[0,2],[1,3],[2,3]])pairs.push([x+lo*a,x+lo*b]);
let checked=0;
for(let t=1;t<=T;t++){
  for(let j=0;j<N;j++)rows[j]^=(rows[j]<<1n)|(rows[j]<<2n);
  if(!(t&1))continue;
  const width=w+2*t,nb=(width+7)>>3,bytes=new Uint8Array(N*nb),idx=Array(N);
  for(let j=0;j<N;j++){
    idx[Number(rows[j]&127n)]=j;
    const s=rows[j].toString(16);
    for(let b=0;b<nb&&2*b<s.length;b++)
      bytes[j*nb+b]=parseInt(s.slice(Math.max(0,s.length-2*b-2),s.length-2*b),16);
  }
  const D=pairs.map(([i,j])=>[idx[i]*nb,idx[j]*nb]);
  const bits=new Uint32Array(width*4),pop=new Uint16Array(width);
  for(let j=w;j<width;j++){
    const b=j>>3,m=1<<(j&7);
    for(let h=0;h<N;h++){
      const [a,z]=D[h];
      if(!((bytes[a+b]^bytes[z+b])&m)){bits[4*j+(h>>5)]|=1<<(h&31);pop[j]++;}
    }
  }
  const adj=Array.from({length:width},()=>[]);
  const dis=(a,b)=>!((bits[4*a]&bits[4*b])|(bits[4*a+1]&bits[4*b+1])|
                       (bits[4*a+2]&bits[4*b+2])|(bits[4*a+3]&bits[4*b+3]));
  for(let i=w;i<width;i++){
    if(!pop[i])throw Error("empty failure mask at "+t);
    for(let j=i+1;j<width;j++)if(pop[i]+pop[j]<=N&&dis(i,j)){
      for(const h of adj[i])if(dis(j,h))throw Error("triangle at "+t);
      adj[j].push(i);
    }
  }
  checked++;
}
if(checked!==601)throw Error("clock count");
```
A repeated fringe read can occur in a solution only when its failure mask is empty, already tested here. Every other solution is a compatibility triangle. The replay uses the right window as an index into the exact propagated rows, not uniform random rows. The independent-column calculation above is logically separate.
