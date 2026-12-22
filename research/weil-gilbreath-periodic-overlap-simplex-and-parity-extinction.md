# Every overlapping K-gap sum leaves a finite simplex, not just an alternating bit

Extend the [K=2 actual-prime fibers](https://github.com/eliottcassidy2000/math/blob/92f733414574c6d8857cadc3d722b08cf4f79fb0/research/weil-gilbreath-overlapping-two-gap-averages-and-exact-two-tape-prime-fibers.md) and contrast the [nonbinary dyadic seam conditions](https://github.com/eliottcassidy2000/abstract-structures/blob/00c1822c13d4742bdb2bfbabe05c46e5a1192578/abstract-concepts/gilbreath-nonbinary-paired-zoom-seam-classifier.md). This is an exact coarse-data result, not an assertion of uniform prime-gap control.

## 1. Exact simplex and parity counts

For a positive integer half-gap word g of length L>=K, supply every overlapping length-K sum and the complete ordered prime residue word mod 2q (including the start). Then all positive integer half-gap words reproducing them are exactly

    h_i = g_i+q(z_(i mod K)),
    sum_(j<K) z_j=0,
    z_j >= -c_j,    c_j=floor((min_(i congruent j mod K) g_i - 1)/q).

Proof: subtract successive box sum equations to obtain period K for the difference; the first equation fixes its zero sum. Equal ordered prime residues with equal start exactly impose differences divisible by q. The coordinate lower bounds are precisely positivity. Conversely these requirements reconstruct the same box sums and residues, including at both ends.

Let C=sum c_j and w_j=z_j+c_j. Then w is a weak composition of C into K ordered slots, so the fiber has exactly binom(C+K-1,K-1) points. This is before testing any extra prime beyond the supplied residue data. If q is odd, classes of the *raw parity difference* are indexed by parity patterns of w, translated by c mod 2. For a pattern of weight m<=C with m≡C mod 2, its exact multiplicity is binom((C-m)/2+K-1,K-1); no other pattern is possible. If q is even, every point has the same raw parity. If C>0, to recover the whole tape by individual coordinate reads w_j, exactly K-1 fixed or adaptive readings are needed: one fewer can see all zeros, leaving C in at least two still-unread slots. Conversely any K-1 determine the last.

## 2. Precisely which binary cyclic marks disappear

For q odd consider d=(h-g) mod 2 on the K periodic coordinates. It has zero sum. Put K=2^v m, m odd, H=2^v. In F2[z]/(z^K-1) the parity of the absolute difference is exactly multiplication by 1+z (up to an invertible monomial shift depending on indexing). On full periods, the subspace of zero-sum marks erased by depth t has dimension

    min(t,H-1).

Indeed z^K-1=(z^m-1)^H=(z+1)^H B, with B coprime to z+1. Multiplying by (z+1)^t is invertible on the B-primary complement, so a killed class must be divisible by B and by (z+1)^max(H-t,0). The zero sum condition requires another minimum exponent one at z=1. Thus the kernel ideal has dimension H-max(1,H-t), as claimed. The formula concerns the linear register, not the attainable subset of a fixed bounded simplex. All abstract zero-sum binary marks can be lifted to zero-sum integer periodic marks by changing one entry by the negative of the even total; choose a sufficiently large positive base tape. On a finite word the full-period test is equivalent to observing a complete period at depth t if L-t>=K. For K=2^v the vector vanishes at depth K-1, so all later existing rows have the same parity, irrespective of actual integer magnitudes. This is sharp in the abstract register. For a non-dyadic period, an invertible odd component survives forever; there is no universal extinction depth.

## 3. Ten possible tetrahedral points, nine prime-admissible, three observed

The actual consecutive-prime word starting 7417 has half-gaps

    g=(8,9,3,1,9,2,3,1);

take K=4 and q=3. Its capacities are (2,0,0,0) and C=2, hence exactly ten possible tapes with identical overlapping four-gap sums and ordered residues mod 6. All span 72. The half-gap apex on D^7 is given by the following complete list:

| w | apex | individual prime admissibility | first occurrence with ending prime <=3,000,000 |
|---|---:|---|---:|
| 0002 | 0 | yes | not found |
| 0011 | 0 | yes | not found |
| 0020 | 2 | no, all residues mod 7 occupied | none |
| 0101 | 6 | yes | not found |
| 0110 | 0 | yes | not found |
| 0200 | 6 | yes | not found |
| 1001 | 0 | yes | 709789 |
| 1010 | 0 | yes | 34429 |
| 1100 | 0 | yes | not found |
| 2000 | 2 | yes | 7417 |

All nine prime-admissible rows pass p=5 and p=7 individually; p=2,3 are built in; p>=11 cannot be exhausted by nine positions. This is admissibility, not proof of occurrence. The three observed consecutive blocks have exactly the same parity for **every** difference row from depth 3 onward. One actual apex is 2 and the other two 0. Zero versus orange is lost even with all rolling four-gap sums, mod-6 prime residues, span and full sufficiently deep parity.

There is a sharp read-budget distinction for this fixture. Query any one raw gap (equivalently one w-coordinate) without repetition. To learn the apex from among the ten rows requires three fixed and three adaptive queries. Removing the single wheel-impossible row changes this to three fixed versus **two adaptive**. Read w_1 (zero based): if 2, apex=6; if 1 read w_3, which yields 0 or 6; if 0 read w_0 (2 maps to 2; 0 and 1 to 0). Among just the three observed rows, w_0 alone suffices. The finite presence list is not an all-prime impossibility certificate for other points. For the nine-row promise any two fixed coordinates have two compatible rows with different apices; for all ten every first coordinate has a branch on which no single second coordinate suffices. These statements also follow directly by checking the rows in the table. 

## Replay
```js
const base=[8,9,3,1,9,2,3,1],c=[2,0,0,0],rows=[];
function go(w,m){
 if(w.length<3){for(let i=0;i<=m;i++)go([...w,i],m-i);return}
 w=[...w,m];let g=base.map((x,i)=>x+3*(w[i%4]-c[i%4])),offs=[0],a=g,par=[];
 for(let v of g)offs.push(offs.at(-1)+2*v);
 while(a.length>1){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));par.push(a.map(x=>x%2))}
 let valid=[5,7].every(p=>Array.from({length:p},(_,s)=>s).some(s=>offs.every(x=>(s+x)%p)));
 rows.push({w,g,offs,valid,apex:a[0],par:par.slice(2)});
}go([],2);
if(rows.length!=10||rows.filter(x=>x.valid).length!=9||new Set(rows.map(x=>JSON.stringify(x.par))).size!=1)throw Error("fiber");
let N=3000000,P=new Uint8Array(N+1);P.fill(1,2);
for(let i=2;i*i<=N;i++)if(P[i])for(let j=i*i;j<=N;j+=i)P[j]=0;
let ps=[];for(let i=3;i<=N;i+=2)if(P[i])ps.push(i);
let lookup=new Map(rows.map((o,i)=>[o.g.join(","),i]));
let first=rows.map(()=>null),counts=rows.map(()=>0);
for(let i=0;i+8<ps.length;i++)if(ps[i]%6==1){
 let h=Array.from({length:8},(_,j)=>(ps[i+j+1]-ps[i+j])/2).join(",");
 if(lookup.has(h)){let j=lookup.get(h);first[j]??=ps[i];counts[j]++}
}
if(first.join()!=[null,null,null,null,null,null,709789,34429,null,7417].join()||counts.reduce((a,b)=>a+b,0)!=3)throw Error("occurrences");
function fixed(B){for(let k=0;k<=4;k++)for(let m=0;m<16;m++)if(m.toString(2).replace(/0/g,"").length==k){let d=new Map(),ok=true;for(let a of B){let key=a.w.filter((_,j)=>(m>>j)&1).join(",");if(d.has(key)&&d.get(key)!=a.apex){ok=false;break}d.set(key,a.apex)}if(ok)return k}}
function adaptive(B,mask=0){if(new Set(B.map(o=>o.apex)).size<=1)return 0;let n=99;for(let i=0;i<4;i++)if(!(mask>>i&1)){let buckets=new Map();for(let o of B){let k=o.w[i];if(!buckets.has(k))buckets.set(k,[]);buckets.get(k).push(o)}if(buckets.size>1)n=Math.min(n,1+Math.max(...[...buckets.values()].map(b=>adaptive(b,mask|1<<i))))}return n}
let banks=[rows,rows.filter(x=>x.valid),rows.filter((x,i)=>first[i]!=null)];
if(banks.map(fixed).join()!="3,3,1"||banks.map(b=>adaptive(b)).join()!="3,2,1")throw Error("budgets");
```

## Archive draws

* [Cyclic Pollock/Moore simplex address tree](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/research/riemann-pollock-moore-cyclic-simplex-tree-and-octahedral-sectors.md): the ten weak compositions of two into four slots are the tetrahedral degree-two lattice, not ten independent binary choices; retained residue labels choose its coordinate system.
* [Binary LFSR primary clocks](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/05-knowledge/results/binary_lfsr_tournament_clocks_20261020/BINARY_LFSR_PRIMARY_CLOCKS.md): separate the nilpotent and invertible primary factors instead of inferring extinction from the total period.
* [Mazur cusp Rule30 integral clock operator](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/05-knowledge/results/rule30_mazur_cusp_clocks_20261209/README.md): distinguish the actual indexed block-sum operator from a clock spectrum. Here subtracting consecutive overlapping sums captures the integer-periodic kernel before any field reduction.

This does not establish a uniform bound on actual-prime runs in Gilbreath. It gives a constructive identification of the remaining marks and an exact test for a stronger coarse-data certificate.
