# Depth-two unit toll: exact all-prime admissibility at caps four and five

Let the positive half-gaps be 3g, so the actual gaps are 6g. Suppose the depth-two read on one margin equals 3 and every deeper margin read vanishes. Descending from the apex first gives D³g=0 (at each stage a row with zero difference is constant; the edge determines that constant). Then D²g is identically 1. Conversely D²g=1 has precisely the specified depth-two and deeper reads on both sides. This does **not** constrain the depth-one reads to equal 0 or each other.

The local rule for successive divided gaps g,h,j is abs(abs(j−h)−abs(h−g))=1. Two previous heights must be kept, not one. Modulo Q=5005=5·7·11·13, keep the state (r,g,h) when r, r+g, r+g+h are units. An arrow rolls the height window by one and sends r to r+g. The wheel permits at most 40 gaps at cap 4 and 79 at cap 5 (longest paths in a DAG, with two gaps already on each start vertex).

The exact **all-prime admissible** maxima for m=3 are **32 and 42**, respectively. For a word of t gaps and offsets s_0=0,s_1,…,s_t given by cumulative gap sums, the prime test at an odd prime p≠3 is that the s_i miss at least one residue: multiplying by 6 is invertible there. Primes 2 and 3 cannot block the pattern, and no prime p>t+1 can be fully covered. The replay descends from the base wheel bound and keeps a counter of distinct cumulative residues at each additional prime. Deletions from a DFS branch restore the counters exactly. The DAG suffix length prunes a branch only if it cannot reach the requested length. Each rejected word is incompatible with actual primes above the tested moduli; for example **33 gaps at cap 4 or 43 at cap 5** are unconditionally impossible above 44 under this depth-two rule. A longer sequence has a prefix of exactly that length with the same local rule.

Cap 4 witness (32 gaps), normalized start 34 modulo 5005:
`3,4,2,3,1,4,2,1,3,2,2,3,3,2,4,3,3,2,2,3,1,2,4,3,1,4,2,3,1,4,2,1`.

Cap 5 witness (42 gaps), normalized start 16 modulo 5005:
`3,4,4,5,5,4,2,3,1,4,2,1,3,2,2,3,3,2,4,3,3,2,2,3,1,2,4,1,3,4,2,3,1,2,4,5,5,4,4,5,3,2`.

Lifting admissibility to consecutive-prime existence is conditional. For each omitted integer position choose a fresh prime bigger than the entire pattern span and force that position composite by CRT. The selected forms remain jointly admissible: at the added primes their fixed residues are nonzero, and at all other primes the full arithmetic progression can assume all residues. Dickson's conjecture then realizes the selected positions simultaneously, with no omitted primes. No unconditional equality example or wall theorem is claimed.

[Depth-one precursor](https://github.com/eliottcassidy2000/math/blob/b1da087d8eeb7af81e2a91633136a82540c1b903/research/gilbreath_depth_one_joint_wheel_gap_cap_frontier_20261214.md).

```js
function maxAdmissible(C) {
  const Q=5005, gcd=(a,b)=>b?gcd(b,a%b):a;
  const unit=Array.from({length:Q},(_,i)=>gcd(i,Q)===1);
  const code=(r,g,h)=>(g*(C+1)+h)*Q+r;
  const decode=v=>[v%Q,Math.floor(v/Q/(C+1)),Math.floor(v/Q)%(C+1)];
  const n=Q*(C+1)**2, indeg=new Int32Array(n), L=new Int32Array(n);
  const edges=new Map(), all=[];
  for(let r=0;r<Q;r++) for(let g=1;g<=C;g++) for(let h=1;h<=C;h++)
    if(unit[r]&&unit[(r+g)%Q]&&unit[(r+g+h)%Q]) {
      const v=code(r,g,h); all.push(v); indeg[v]=1; L[v]=2;
    }
  for(const v of all) {
    const [r,g,h]=decode(v), a=[];
    for(let j=1;j<=C;j++)
      if(Math.abs(Math.abs(j-h)-Math.abs(h-g))===1) {
        const w=code((r+g)%Q,h,j); if(indeg[w]) { a.push(w); ++indeg[w]; }
      }
    edges.set(v,a);
  }
  const order=all.filter(v=>indeg[v]===1);
  for(let i=0;i<order.length;i++) for(const w of edges.get(order[i]))
    if(--indeg[w]===1)order.push(w);
  if(order.length!==all.length) throw Error("wheel has a cycle");
  let cap=0;
  for(let i=order.length-1;i>=0;i--) {
    const v=order[i]; for(const w of edges.get(v))L[v]=Math.max(L[v],1+L[w]);
    cap=Math.max(cap,L[v]);
  }
  const prime=p=>Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(d=>p%d);
  for(let t=cap;t>=2;t--) {
    const ps=[]; for(let p=5;p<=t+1;p++)if(Q%p&&prime(p))ps.push(p);
    const counts=ps.map(p=>new Uint16Array(p)), used=ps.map(()=>0);
    function push(s) {
      let ok=true;
      ps.forEach((p,i)=>{if(counts[i][s%p]++===0&&++used[i]===p)ok=false;});
      return ok;
    }
    function pop(s) {ps.forEach((p,i)=>{if(--counts[i][s%p]===0)--used[i];});}
    function extend(v,k,s,word) {
      if(k===t)return word.slice();
      for(const w of edges.get(v))if(k-1+L[w]>=t) {
        const j=decode(w)[2]; word.push(j);
        const result=push(s+j)&&extend(w,k+1,s+j,word);
        pop(s+j); word.pop(); if(result)return result;
      }
    }
    for(const v of all)if(L[v]>=t) {
      const [r,g,h]=decode(v); push(0);push(g);push(g+h);
      const word=extend(v,2,g+h,[g,h]); pop(g+h);pop(g);pop(0);
      if(word)return {cap,t,r,word};
    }
  }
}
console.log(maxAdmissible(4));
console.log(maxAdmissible(5));
```
