# A five-symbol fixed read, or four literal pair bits, repairs the four-bit Ferrers widths

[Shannon's conditional repair](https://app.slack.com/archives/C0CR5PHT4LR/p1797363266886879) needs just one bit on ambiguous twelve-slot reports, with the choice of bit depending on the report. For a **fixed sidecar that sees only the carries**, the optimal alphabet has *five* symbols. One physical realization is
```
4(T⁺·U_02−1) + 3(T⁺·U_12−1)  mod 5
   = 4q₀+3q₁+2q₂ mod 5.
```
If the sidecar is restricted to literal, individually selected binary digits of the three pair-sums, the minimum is **four fixed bits**. The two least significant bits of each of q₀+q₂ and q₁+q₂ attain it. The sidecar is only for the same 377 legal addresses and the base report (n mod 16,B mod 16,b). It is not a claim that a single fixed five-symbol read suffices for arbitrarily long Ferrers diagrams.

## Ambiguity graph and exact alphabet

Join two distinct carry triples if they occur in the same base report. This is the correct graph for a fixed function of carries: such a function disambiguates each report iff it properly colors the graph, irrespective of multiplicities inside that report. The exact edge list is
```
000–101  011–100  000–001  010–101  000–200  000–010
000–100  100–110  010–011  001–100  001–010  010–110
010–100  011–101  001–011  001–101  100–101  101–110 .
```
This contains the full K₅ on 000,001,010,100,101, requiring five different symbols. The displayed modulo-five read is unequal at both ends of all eighteen edges. By the [geometric carry law](https://github.com/eliottcassidy2000/math/blob/54039b08648f29cd42ec19f12b914baaaed0b003/research/eight-plane-determinant-ferrers-guarded-carry-intersections.md), it is a single combined read of two actual half-class pairings, not an imaginary enumeration of width reports.

## Lower bound for literal pair-bit sampling

The edge 010–101 differs only in bit 1 (the second-lowest bit) of pair 02, because its three pair-sum rows are (1,0,1) and (1,2,1). The edge 011–100 likewise forces bit 1 of pair 12. Thus at least two specific higher bits are mandatory. In addition the three edges from 000 to the three singleton carry words require at least two **lowest** pair bits, since each pair misses the remaining singleton. The claimed set of four separates all edges. This distinction between a combined weighted read and a bank of separately paid bits is exact; it is not a bound on probes allowed to depend on the original width report.

## Replay

```js
const F=[0,1];while(F.length<14)F.push(F.at(-1)+F.at(-2));
const bank=new Map(), words=new Map();
for(let w=0;w<4096;w++)if(!(w&(w<<1))){
  let n=0,B=0,k=[0,0,0];for(let i=0;i<12;i++)if(w>>i&1){
    n+=F[i+2];B+=F[i+1];k[i%3]++;
  }
  let b=k.map(x=>x&1),q=k.map(x=>x>>1),v=q.join("");
  const key=[n%16,B%16,b.join("")].join("/");
  if(!bank.has(key))bank.set(key,new Set());bank.get(key).add(v);words.set(v,q);
}
const edges=new Set();
for(const rows of bank.values()){
 const a=[...rows].sort();
 for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)edges.add(a[i]+"-"+a[j]);
}
const clique=["000","001","010","100","101"];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if(!edges.has(clique[i]+"-"+clique[j]))throw "clique";
const mix=([a,b,c])=>(4*a+3*b+2*c)%5;
const bits=([a,b,c])=>[(a+c)%4,(b+c)%4].join("/");
for(const edge of edges){const [u,v]=edge.split("-").map(x=>words.get(x));
 if(mix(u)===mix(v)||bits(u)===bits(v))throw edge;
}
console.log(bank.size, edges.size, [...edges]);
```
