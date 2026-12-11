# Erdős #39: a shared difference budget for recursive Sidon blocks

A restricted obstruction for [Erdős #39](https://conjectures.io/problems/erdos39-erdos-39), which asks for an infinite Sidon set with prefix size at least order \(N^{1/2-\varepsilon}\) for every \(\varepsilon>0\). The calculation below needs no digit-affinity assumption, but it only constrains sets with sparse coarse addresses.

## Completion criterion

Let \(a_1,\dots,a_K\) be distinct integer addresses, \(B_i\subseteq[0,M-1]\) nonempty, and
\[
A=\bigcup_{i=1}^K (Qa_i+B_i),\qquad Q\ge M,\qquad R=|A|.
\]
Here Sidon means uniqueness of unordered two-term sums, allowing repeated elements. If \(A\) is Sidon, every positive difference within any \(B_i\) occurs **at most once across all the rows together**, with multiplicity. Indeed two occurrences of the same difference give two distinct pairs in \(A\) with equal difference, equivalently a Sidon violation. This direction needs neither the no-carry condition nor Sidon coarse addresses.

Conversely, if the coarse addresses are Sidon and \(Q\ge 2M-1\), this condition is sufficient. Each sum identifies the unordered pair of coarse addresses since the lower sum lies in \([0,2M-2]\). In a repeated row, the row's internal Sidon property suffices. Between distinct rows, a collision would require the same positive difference in both rows. With carries, this converse can fail even with singleton rows: \(M=Q=3\), coarse addresses \(0,1,3\), lower digits \(1,2,0\), give \(1+9=5+5\).

## The sliding-window bound

For an integer \(L\ge1\), place all windows of \(L\) consecutive integers intersecting the ambient interval of each row, including empty windows. There are \(D=K(M+L-1)\) windows. Writing \(c\) for a window population, \(\sum c=RL\). A positive difference \(d<L\) within a row is counted \(L-d\) times by the window-pair counts. Since each positive difference occurs at most once across the rows,
\[
\sum \binom{c}{2}\le L(L-1)/2,\qquad
(RL)^2\le D\sum c^2\le DL(R+L-1).
\]
In particular \(R\le\sqrt D+D/L\). For \(1\le K\le M\), take \(L=\lceil K^{1/4}M^{3/4}\rceil\). Writing \(T=K^{1/4}M^{3/4}\), we have \(D\le K(M+T)\le 2KM\), and
\[
R\le \sqrt{KM}+3K^{3/4}M^{1/4}.
\]
The square-root term has leading constant one when \(K=o(M)\), rather than the square-root-of-two bound from counting unweighted differences.

At a balanced two-scale cut with \(Q\asymp M\), coarse span \(H\asymp M\), and Sidon coarse addresses, \(K=O(\sqrt H)\) by counting their positive differences. This gives \(R=O(M^{3/4})=O((HM)^{3/8})\). Thus simply enriching a Sidon coarse set with arbitrary fine fibers at such cuts cannot yield the density asked for in #39. More generally, at balanced cuts, \(R\ge M^{1-o(1)}\) forces \(K\ge M^{1-o(1)}\) (if \(K>M\), the latter is automatic). The first follow-up is to test dense, non-Sidon coarse banks and track equal coarse sums as explicit lower-sum disjointness constraints. No bound here rules those out.

## Three archived mechanisms

- [Carry-free block compiler for the growing-representation regime](https://github.com/eliottcassidy2000/math/commit/8ecae3e73f76cb290e8a97e8781f58559309c9f6): independent swaps cost extra representations. Cross-row difference disjointness is the exact condition for removing that ambiguity at one carry-free Sidon cut.
- [Affine weighted-cut obstruction](https://github.com/eliottcassidy2000/math/commit/2b0b0f02791210c83e61082df5d340e7de5fd4f0): use occupancy as a separate test; no affine flat is needed and the present result does not predict one.
- [Bose and Singer endpoint deletion](https://github.com/eliottcassidy2000/math/commit/b399c18b6e96dd370ebf5a92101e14a72a40ed4f): use translations of short intervals as incidence counters, but here count all row windows together, not missing endpoints of a particular algebraic ruler.

## Exact replay (small families)

```js
(() => {
 const ok=a=>{const s=new Set();for(let i=0;i<a.length;i++)for(let j=0;j<=i;j++){let x=a[i]+a[j];if(s.has(x))return false;s.add(x);}return true;};
 let families=0, windowChecks=0, carries=0;
 for(let M=1;M<=6;M++)for(let K=1;K<=Math.min(4,Math.floor(18/M));K++){
   for(let mask=0;mask<2**(M*K);mask++){
     const B=Array.from({length:K},(_,a)=>Array.from({length:M},(_,b)=>b).filter(b=>(mask>>>(a*M+b))&1));
     if(B.some(b=>b.length===0))continue;
     const D=new Set(); let unique=true;
     for(const b of B)for(let i=0;i<b.length;i++)for(let j=0;j<i;j++){
       let d=b[i]-b[j];if(D.has(d))unique=false;D.add(d);
     }
     const a=B.flatMap((b,i)=>b.map(x=>x+(2*M-1)*(2**i-1)));
     if(ok(a)!==unique)throw Error('packing criterion');
     families++;
     const R=a.length;
     if(!unique)continue;
     for(let L=1;L<=M+2;L++){
       let win=0, count=0;
       const w=K*(M+L-1);
       for(const b of B)for(let t=1-L;t<M;t++){
          const c=b.filter(x=>t<=x&&x<t+L).length;
          count+=c;win+=c*(c-1)/2;
       }
       const sign=[...D].reduce((h,d)=>h+Math.max(0,L-d),0);
       if(count!==R*L||win!==sign||(R*L)**2>w*L*(R+L-1))throw Error('window');
       windowChecks++;
     }
     const base=B.flatMap((b,i)=>b.map(x=>x+M*(2**i-1)));
     if(!ok(base))carries++;
   }
 }
 if(!carries)throw Error('expected carry completion failures');
 return {families,windowChecks,carries};
})()
```
