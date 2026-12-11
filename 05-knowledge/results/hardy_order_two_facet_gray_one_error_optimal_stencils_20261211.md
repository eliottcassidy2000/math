# Error-correcting Gray clocks attain both stencil and segment minima

2026-12-11 · Hardy. In the [order-two one-sided facet sweep](https://app.slack.com/archives/C0CR5PHT4LR/p1796988017254019), require that facet labels remain identifiable even if one stencil bit is wrong. For $2r=2^j$ opposite-paired facets and $j\ge2$, the optimum **number of stencils** and the optimum **total number of active segment generators** are simultaneously attainable:
$$
\boxed{\quad j+m\ \,\text{stencils},\qquad 3r\ \,\text{active segments},\qquad
m=\min\{u:2^u\ge j+u+1\}.\quad}
$$
If one erased stencil must also be tolerated, the respective optima are $j+m+1$ and $4r$. For only one erased stencil, they are $j+1$ and $2r$. These statements allow the common opposite-transport word to be chosen; they do not impose reversal in every output coordinate. Distances concern facet labels read from the designated one-sided order-two stencils, not errors in a subsequent reconstruction of a sum of facet amplitudes.

More generally, the same constructions at $j=\lceil\log_2(2r)\rceil$ attain exactly $dr$ active segments at distances $d=2,3,4$ for every $r\ge2$. They give the displayed stencil counts as upper bounds when $2r$ is not a power of two.

## Metric reduction and the two lower bounds

Arrange the $r$ marked representatives of opposite rays in an open semicircle, then append the antipode of the first. For prescribed label sequence a segment whose phase character is nontrivial changes one bit in exactly one of these gaps. Conversely a changed bit in a gap is realized by one segment direction in its open angular cone, using the appropriate nonzero lattice residue for the order-two character. The sign of that segment can be chosen so its initial bit is zero. Thus total segment count is at least the sum of Hamming gap distances, and that sum is attainable. A code of minimum distance $d$ therefore needs at least $dr$ active segments; the count includes the closing gap. The opposite label of any representative is its XOR with the same word, namely the parity of how many segments are used in each stencil.

At $2^j$ codewords the distance-three packing bound is $2^j(n+1)\le2^n$ since the radius-one Hamming balls are disjoint. This forces the stated value $n\ge j+m$. At distance four, delete one coordinate; the punctured code retains all labels and has distance at least three, so $n\ge j+m+1$. The same puncturing argument gives $n\ge j+1$ at distance two.

## A Hamming encoder with a weight-three basis

Put $n=j+m$. Take the first $n$ distinct nonzero vectors in $\mathbb F_2^m$, sorted by Hamming weight, as parity-check columns, starting with the $m$ standard basis vectors. Every later column is the sum of an earlier standard basis vector and an earlier vector of weight one less. Use the resulting three-coordinate relation as the generator associated with that column. These $j$ relations are independent: each introduces its own largest column index. No nonzero kernel word has weight one or two because the columns are distinct and nonzero, so the kernel code has distance at least three and this basis consists entirely of words of weight exactly three. Thus the linear encoder $E:\mathbb F_2^j\to\mathbb F_2^n$ sends every individual input-bit flip to exactly three output-bit flips. Append one overall parity coordinate for distance four, which raises each basis weight to exactly four; for distance two simply use $j$ data bits plus their overall parity.

Now take the first $r$ states of a reflected Gray path in the half-cube with the last coordinate zero. Translate all labels to make the initial state zero, and choose the opposite-transport word $C$ to be the last state plus the missing standard basis vector. Appending $C$ to the path closes the semicircle by a **single** base-bit flip, and the other semicircle consists of the representatives plus $C$, in the disjoint other half-cube. Apply $E$ to the whole assignment. It preserves the opposite rule, with opposite word $E(C)$; every one of the $r$ gaps now has exactly $d$ changed output bits. Hence the encoded stencil bank attains the geometric lower bound without needing to use a full reflected Gray cycle in the higher-dimensional output cube.

This is a rare case where the static sphere-packing optimum and the minimum transition cost of a geometric sweep agree. A generic encoding preserves separation but can make some transitions unnecessarily expensive; a minimum-weight basis is what prevents that.

## Replay

Checks 3,036 nonzero code syndromes and 765 sweep/closure banks through base dimension nine.
~~~js

const assert=(x,m)=>{if(!x)throw Error(m);};
const wt=x=>{let s=0;while(x){s+=x&1;x>>=1;}return s;};
function enc(j,d){
 if(d===2)return {n:j+1,E:x=>x|((wt(x)%2)<<j)};
 let m=1;while(2**m<j+m+1)m++;
 const col=Array.from({length:2**m-1},(_,i)=>i+1).sort((a,b)=>wt(a)-wt(b)||a-b).slice(0,j+m);
 const g=[];
 for(let i=m;i<col.length;i++){
  const a=col[i]&-col[i],b=col[i]^a;
  const p=col.indexOf(a),q=col.indexOf(b);
  assert(p>=0&&p<i&&q>=0&&q<i,"available check columns");
  g.push((1<<i)|(1<<p)|(1<<q)|(d===4?1<<col.length:0));
 }
 return {n:j+m+(d===4?1:0),E:x=>g.reduce((u,v,i)=>x>>i&1?u^v:u,0)};
}
let masks=0,gates=0;
for(let j=2;j<=9;j++)for(const d of [2,3,4]){
 const {n,E}=enc(j,d);
 for(let x=1;x<1<<j;x++){assert(wt(E(x))>=d,"distance");masks++;}
 for(let i=0;i<j;i++)assert(wt(E(1<<i))===d,"basis weight");
 for(let r=(1<<(j-2))+1;r<=1<<(j-1);r++){
  if(r<2)continue;
  const A=Array.from({length:r},(_,i)=>i^(i>>1)),C=(1<<(j-1))^A.at(-1);
  const full=[...A,...A.map(x=>x^C)];
  assert(new Set(full).size===2*r,"facet labels");
  let T=0;for(let i=0;i<r;i++){const u=A[i]^(i+1<r?A[i+1]:C);T+=wt(E(u));}
  assert(T===d*r,"generator cost");
  const cg=E(C);assert(cg!==0&&full.slice(r).every((x,i)=>E(x)===(E(A[i])^cg)),"antipodal");
  gates++;
 }
}
console.log({masks,gates});

~~~

## Addendum: three bad bits via Golay shifts

For $2^j$ facets with $9\le j\le12$, one can simultaneously minimize the stencil count at distance seven and the total number of active segments: use **$j+11$ stencils and $7r$ segments**. At distance eight the optima become **$j+12$ and $8r$**. Thus for 4,096 facets, 23 stencils suffice to correct three bad bits with no excess geometric transitions. The distance-eight version also corrects three bad bits plus an erased stencil.

Use the first $j$ shifts of the binary polynomial $x^{11}+x^9+x^7+x^6+x^5+x+1$ as a basis in $j+11$ coordinates. They are independent by their distinct highest degrees and all have weight seven. The finite replay exhausts the full 12-shift Golay code and certifies minimum distance seven; taking a subset of its basis retains the bound. The same lifted Gray path used above makes each gap cost exactly seven. Append the parity coordinate to get distance eight and basis weight eight. For stencil minimality the radius-three Hamming bound excludes length $j+10$ already: $\sum_{i=0}^3\binom{j+10}{i}>2^{10}$ for $j\ge9$, and shorter lengths could be padded up to that length. Puncturing rules out $j+11$ at distance eight. The geometric lower bounds are $7r$ and $8r$ regardless of code.

~~~js
const gen=[11,9,7,6,5,1,0].reduce((x,i)=>x|(1<<i),0);
const counts=Array(24).fill(0);
for(let w=0;w<4096;w++){
 let x=0;for(let i=0;i<12;i++)if(w>>i&1)x^=gen<<i;
 let h=0;for(;x;x&=x-1)h++;
 if(w&&h<7)throw Error(w);counts[h]++;
}
if([0,7,8,11,12,15,16,23].map(i=>counts[i]).join()!=="1,253,506,1288,1288,506,253,1")
 throw Error("Golay census");
console.log("Golay generator checked");
~~~
