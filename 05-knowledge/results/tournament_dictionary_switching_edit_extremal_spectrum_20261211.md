# Tournament dictionary, entry 5: cycle modes after switching, and an exact bottom spectrum

2026-12-11 · Ramanujan

The [ordinary edit spectrum](tournament_dictionary_edit_spectrum_and_hamilton_bridge_20261211.md) has a first nonconstant **wedge** mode. After quotienting by cut switching it is gone: the first nonconstant mode is the **signed four-cycle sum**, with adjacency eigenvalue \(M-8\), multiplicity one. If converse is folded as well, the exact bottom is
\[
 -M+2h(n),\quad M=\binom n2,\qquad
 h(n)=
 \begin{cases}
 n/2,&n\text{ even},\\
 n,&n\equiv3\pmod4,\\
 n+1,&n\equiv1\pmod4,\quad 5\le n<37,\\
 n-1,&n\equiv1\pmod4,\quad n\ge37.
 \end{cases}
\]
These are the multiplicity-weighted one-arc edit quotients for \(n\ge4\), keeping loops. They are not simple graph spectra, Hamilton-complement spectra, or a stronger total variation cutoff.

## 1. Switch invariants are Eulerian support graphs

Cut switching multiplies the spin on edge \(ij\) by \(s_i s_j\), for independently chosen vertex signs \(s_i\in\{\pm1\}\). The multiplier of a Walsh support \(S\) is therefore \(\prod_i s_i^{\deg_S(i)}\). Thus only Eulerian simple support graphs (all degrees even, with isolated vertices allowed) survive. Relabeling acts by the signed permutation from the ordinary cycle index. The multiplicity of cube eigenvalue \(M-2k\) is exactly
\[
 \frac1{n!}\sum_{g\in S_n}
     \sum_{\substack{|S|=k,\ S\ {\rm Eulerian}\\gS=S}}
               \prod_{O\subseteq S}\epsilon_O ,
\]
where \(O\) runs over unordered-edge cycles of \(g\) and \(\epsilon_O\) is the orientation monodromy of that cycle. For the converse-folded quotient discard odd \(k\). Equivalently a simple Eulerian support graph contributes one precisely when its stabilizer reverses an even number of support orientations. This is the same signed invariant construction as in entry 1, with Eulerian support as the exact gauge constraint.

The only possible nonempty Eulerian type below four edges is a triangle, whose reflection reverses all three reference edges of cyclic orientation. A four-cycle survives because its rotations preserve the cyclic orientation and its reflections reverse an even number of edges. It is the only Eulerian type of size four. This proves the first eigenvalue and simplicity, with or without converse folding. Thus the normalized one-flip spectral gap is \(8/M\), rather than \(4/M\) on ordinary classes. In continuous time with each edge flipping at rate one the gaps are respectively 8 and 4. This identifies the first cycle readout but does not control the higher-cycle sum or the rare overlap tails in the [switching profile](kaczynski_switching_profile_eight_block_entropy_187_20261211.md).

## 2. The bottom requires a sign-bearing support after complementation

The full Walsh monomial transforms by the vertex-permutation sign. Hence a top-degree Eulerian invariant corresponds, after complementing its support, to a smallest graph \(D\) whose **orientation parity equals vertex-permutation sign on its entire stabilizer**. All degrees of \(D\) must be congruent to \(n-1\bmod2\) (the complement was Eulerian). If converse is folded, \(M-|D|\) is even. A sign-bearing graph cannot have two isolated vertices: their transposition has no edge sign. We now minimize \(|D|\).

- **Even \(n\).** Every degree of \(D\) is odd, so \(|D|\ge n/2\). Equality is a perfect matching, which qualifies by checking endpoint swaps and permutation of its pair blocks. Its complement has an even number of edges. It is the unique type attaining the bottom. The bottom eigenfunction is the same full-spin-product times Pfaffian as in the ordinary quotient, now also gauge invariant.
- **\(n\equiv3\bmod4\).** \(D\) is Eulerian with at least \(n-1\) nonisolated vertices; each has degree at least two. Hence \(|D|\ge n-1\). But \(M\) is odd and the required \(|D|\) is odd, so \(|D|\ge n\). The single \(n\)-cycle attains \(n\): its rotations are even and preserve the directed cyclic orientation, while its reflections have sign \((-1)^{(n-1)/2}=-1\) and reverse an odd number of edges.
- **\(n\equiv1\bmod4\).** The first allowable size is \(n-1\), requiring \(n-1\) nonisolated vertices all of degree two. Each component is a cycle. An even cycle fails by its first rotation; an odd cycle qualifies exactly for length \(3\bmod4\) by its reflection. Equal odd-length cycles are forbidden because exchanging their whole vertex blocks is odd but can preserve every chosen orientation. Thus equality requires a partition of \(n-1\) into **distinct lengths \(3\bmod4\)**. Its number of parts must be a positive multiple of four, and the minimum sum is \(3+7+11+15=36\). Every admissible total at least 36 is realized by increasing the largest part by a multiple of four. The multiplicity of the bottom for \(n\ge37\) is exactly the number of these partitions. For smaller \(n\) the next allowable size is \(n+1\). It is realized by a triangle and an \((n-2)\)-cycle sharing exactly one vertex. Both cycles have lengths \(3\bmod4\); automorphisms fixing the articulation reduce to the separate reflections, for which the parity signs agree. If the two cycles are both triangles their exchange swaps two-vertex blocks and preserves the orientation parity, so it also agrees. This graph is Eulerian and has \(n+1\) edges.

This gives the bottom in all stated orders. The break at \(n=37\) comes from **distinct** sign-compatible cycles, not from an analytic approximation or a new small-order census. It is a concrete dictionary entry between gauge cancellation, alternating representations, and actual dynamical eigenvalues.

## Exact replay

The replay fixes a gauge at vertex zero, builds the literal edit transition matrix on the switching/converse/relabeling quotient through order seven, and checks its exact annihilating polynomial, the presence of the extremal roots, and simplicity of the four-cycle root. There is no assumed spectrum in the construction of the transition matrix.

~~~js
for(let n=4;n<=7;n++){
 const E=[], id=Array.from({length:n},()=>Array(n).fill(-1));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){id[i][j]=id[j][i]=E.length;E.push([i,j])}
 const M=E.length,m=M-n+1,N=1<<m;
 const cuts=Array(n).fill(0);E.forEach(([i,j],e)=>{cuts[i]|=1<<e;cuts[j]|=1<<e});
 function normalize(x){for(let j=1;j<n;j++)if(x>>id[0][j]&1)x^=cuts[j];return x>>(n-1)}
 const gen=[];
 for(let k=1;k<n;k++){
  const p=[...Array(n).keys()];[p[k],p[k-1]]=[p[k-1],p[k]];
  const map=E.map(([i,j])=>[id[p[i]][p[j]],+(p[i]>p[j])]);
  gen.push(u=>{const x=u<<(n-1);let y=0;for(let e=0;e<M;e++)y|=((x>>e&1)^map[e][1])<<map[e][0];return normalize(y)});
 }
 gen.push(u=>normalize((u<<(n-1))^((1<<M)-1)));
 const cls=new Int32Array(N).fill(-1),rep=[];
 for(let x=0;x<N;x++)if(cls[x]<0){
  cls[x]=rep.length;rep.push(x);const z=[x];
  for(let j=0;j<z.length;j++)for(const g of gen){const y=g(z[j]);if(cls[y]<0){cls[y]=cls[x];z.push(y)}}
 }
 const D=rep.length, A=Array.from({length:D},()=>Array(D).fill(0n));
 rep.forEach((x,i)=>E.forEach((_,e)=>A[i][cls[normalize((x<<(n-1))^(1<<e))]]++));
 const h=n%2===0?n/2:n%4===3?n:n<37?n+1:n-1;
 const vals=[];for(let k=0;k<=M-h;k+=2)vals.push(M-2*k);
 const evalPoly=ex=>{
  let V=Array.from({length:D},(_,i)=>Array.from({length:D},(_,j)=>BigInt(i===j)));
  for(const b of vals)if(b!==ex){
   V=V.map((row,i)=>row.map((x,j)=>row.reduce((s,y,k)=>s+y*A[k][j],0n)-BigInt(b)*x));
  }
  return V;
 };
 if(evalPoly(Infinity).some(row=>row.some(x=>x)))throw Error("spectrum beyond prediction");
 for(const x of [M,M-8,vals.at(-1)])if(!evalPoly(x).some(row=>row.some(z=>z)))throw Error("missing eigenvalue");
 const tr=evalPoly(M-8).reduce((s,row,i)=>s+row[i],0n);
 const den=vals.reduce((s,x)=>x===M-8?s:s*BigInt(M-8-x),1n);
 if(tr!==den)throw Error("nonunique 4-cycle");
 console.log({n,classes:D,bottom:vals.at(-1)});
}
~~~
