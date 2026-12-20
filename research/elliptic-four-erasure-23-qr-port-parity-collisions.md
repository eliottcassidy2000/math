# QR port parity: two named rows can force the whole functional

Continue [Euler's QR forced-inside parity lemma](https://github.com/eliottcassidy2000/math/blob/dfe05dee00fc7f0fd2ec6d936f4f89288ff82bef/research/euler-elliptic-four-erasure-23-qr-forced-inside-bits.md) in the [23-lane canonical residual](https://github.com/eliottcassidy2000/math/blob/ea3d602e67cbd3cd54fb3dffea2d0ef12dedc1aa/research/elliptic-four-erasure-23-qr-residual-pivot-orbits.md). A **single-port seven-row** has six outside coordinates and one inside the pinned seven-row; call that inside coordinate its port. For port i, L_i is the parity of the other six inside bits of a lift. Since toggling the pinned row preserves this parity, L_i is a well-defined linear functional on the QR outside code D.

For every outside support t of a single-port seven-row, the tight competitors u with wt(u outside t)=2 must have L_i(u)=1: their two lifts must each contribute three at the six free inside sites. The outside parity functional p(u)=wt(u) mod 2 solves *every* such system, because all tight outside words are odd in this residual code (replayed below). A row also gives L_i(t)=0, already implied by the tight equations since any one tight u is paired with u+t.

## Sharp same-port compatibility census

Two rows in one port already share their inside site, so their outside supports must meet in at most one. Across the 44 possible outside six-sets:
- There are 198 admissible outside pairs. In **94** the common functional is uniquely the outside parity p; in **104** it has exactly one other possible value.
- There are **56** eligible triples; each forces L_i=p.
- No four outside six-sets meet pairwise in at most one, so a port hosts at most three single-port seven-rows, even before using any other constraints.

These counts are over labeled outside sets, not orbit counts. They imply a routing restriction on an otherwise unknown lift. **Once a port has L_i=p**, every single-port seven-row uses that same port; any two-port seven-row must include it; and a seven-row with no inside site is impossible. Indeed evaluate L_i on a named row: if its inside mask is S, the parity is |S|−1[i in S] mod 2, which must equal the parity of its outside support. In particular, if there are single-port seven-rows in different ports, none of their same-port pairs can belong to the 94 forced-parity pairs.

This is stronger than knowing four or five equations separately on each row. It filters the sharing of named ports before solving for a common lift. It does not exclude 23 lanes.

## Exact replay

```js
const G=[313,626,1252,2504,5008,10016,20032,40064], D=[0];
for(const g of G)D.push(...D.map(x=>x^g));
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const C=Array.from({length:256},(_,i)=>i).filter(i=>pc(D[i])===6), L=new Map();
for(const t of C){
 const tight=D.map((u,i)=>i&&i!==t&&pc(u&~D[t])===2?i:0).filter(Boolean);
 if(!tight.every(u=>pc(D[u])%2))throw Error("outside parity");
 L.set(t,Array.from({length:256},(_,l)=>l).filter(l=>tight.every(u=>pc(l&u)%2)));
}
const meet=(a,b)=>pc(D[a]&D[b])<=1;
const H={},J={};let quad=0;
for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++)if(meet(C[i],C[j])){
 const S=L.get(C[i]).filter(l=>L.get(C[j]).includes(l));H[S.length]=(H[S.length]||0)+1;
 for(let k=j+1;k<C.length;k++)if(meet(C[i],C[k])&&meet(C[j],C[k])){
  const T=S.filter(l=>L.get(C[k]).includes(l));J[T.length]=(J[T.length]||0)+1;
  for(let m=k+1;m<C.length;m++)if([i,j,k].every(q=>meet(C[q],C[m])))quad++;
 }
}
if(H[1]!==94||H[2]!==104||J[1]!==56||quad)throw Error({H,J,quad});
console.log(H,J,quad);
```

The [named no-reread readout](https://github.com/eliottcassidy2000/math/blob/2fed35df560b77b572bc8b4c0a8b9b4f33392991/research/sudoku-full-stack-six-adaptive-no-rereads.md) distinguishes reusing a registered coordinate from asking a new one; the [Golay puncture ledger](https://github.com/eliottcassidy2000/math/blob/92ff8f3d24317d064f882498ebc0f50b7c9889c6/research/euler-elliptic-three-erasures-golay-puncture-hyperplane.md) similarly exposes a parity functional after forgetting one lane; and the [retimed handoff](https://github.com/eliottcassidy2000/math/blob/11c9a2a6922985d9c5ca035abc301aa6203f8e1c/research/gilbreath-quartic-guard-placement-retiming-and-eleven-waiver-profile.md) is a reminder that separately feasible rows need not share a jointly feasible address.
