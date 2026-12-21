# Thirteen ordered types of nine-row border circuits

This continues the [seven-row obstruction test](https://github.com/eliottcassidy2000/math/blob/02867164195b934984d158f65faf192fcc6aae07/research/euclid-tower-asymmetric-seven-probe-seven-row-border-obstructions.md). A partial nonzero null matching, with no repeated address on either leg, gives a nine-row border contradiction precisely when its nine tensors sum to zero. Up to independent binary coordinate changes on the two legs and simultaneous reordering, there are **13 ordered types**: four of rank \((4,5)\), four of rank \((5,4)\), and five of rank \((4,4)\). If interchanging the legs is allowed, there are **eight** types.

A nine-row contradiction here is inclusion-minimal even as a binary linear relation. An odd proper subrelation of size at most five is impossible by the rank bound; one of size seven would leave a relation of length two, impossible for distinct rank-one rows. The same argument applied to the complementary subset rules out an even proper subrelation.

## Reduction to nine points and one codeword coset

Arrange the address vectors as columns of \(X,Y\), so the obstruction is \(XY^{\mathsf T}=0\). Each rank is at least four because there are nine distinct nonzero labels, and their ranks sum to at most nine. Take the rank-four leg for \(X\), and identify its columns with a set \(S\) of nine nonzero binary four-vectors. Let \(C\) be its four-dimensional row code in \(\mathbf F_2^9\). Then
$$
\operatorname{row}(Y)\subset C^\perp.
$$
A generator matrix of a code \(D\) has a zero or repeated column exactly when \(D^\perp\) contains a word of weight one or two; the equivalence follows by testing the corresponding coordinate vector or sum of two coordinate vectors. Thus:
* If \(\operatorname{rank}Y=5\), then \(\operatorname{row}(Y)=C^\perp\). The only condition is that \(C\) have minimum weight at least three, and the labels of \(Y\) are determined up to a change of basis.
* If \(\operatorname{rank}Y=4\), then \(\operatorname{row}(Y)=(C+\langle t\rangle)^\perp\) for a nonzero coset \(t+C\). Both \(C\) and \(t+C\) must avoid weights one and two. Two eligible cosets are equivalent exactly under the coordinate permutations induced by the stabilizer of \(S\) in \(\mathrm{GL}_4(2)\).

The table uses low-bit-first integer labels for four-vectors and for the nine-bit coset representative, using the listed order of \(S\). Representatives have the smallest integer in their stabilizer orbit of cosets.

| Row | \(S\) | Orbit size of \(S\) | Minimum weight of \(C\) | Eligible cosets | \((4,4)\) orbit representatives (orbit sizes) |
|---|---|---:|---:|---:|---|
| 0 | 1,2,3,4,5,6,7,8,9 | 420 | 2 | 0 | none |
| 1 | 1,2,3,4,5,6,8,9,10 | 1680 | 3 | 1 | 7 (1) |
| 2 | 1,2,4,5,6,7,8,9,10 | 2520 | 3 | 2 | 13 (2) |
| 3 | 1,4,5,6,7,8,9,10,11 | 105 | 4 | 1 | 7 (1) |
| 4 | 2,3,4,5,7,8,9,10,12 | 280 | 4 | 7 | 7 (6), 31 (1) |

When transposing the legs, \((1,7)\) and \((4,7)\) exchange, and the other three rank-\((4,4)\) types are fixed. The rank-\((4,5)\) types exchange with the four rank-\((5,4)\) types. Thus the unordered count is \(4+4=8\).

## Short integer replay

The following standalone JS reproduces the orbit table and its leg-swap check. The 9-point subsets are closed under coordinate transvections; the exact set stabilizers are computed from all 20,160 invertible four-by-four binary matrices.

```js
const V=Array.from({length:15},(_,i)=>i+1);
const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const C=S=>[0,...V.map(a=>S.reduce((z,x,i)=>z|((wt(a&x)&1)<<i),0))];
const trans=[];
for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i!==j)
  trans.push(V.map(x=>x^((x>>j&1)<<i)));
const action=(m,g)=>V.reduce((z,_,i)=>z|((m>>i&1)<<(g[i]-1)),0);
const all=[];
for(const a of V) for(const b of V) if(a!==b)
for(const c of V) if(![a,b,a^b].includes(c))
for(const d of V) if(![a,b,c,a^b,a^c,b^c,a^b^c].includes(d))
  all.push(V.map(x=>(x&1?a:0)^(x&2?b:0)^(x&4?c:0)^(x&8?d:0)));
const perm=(m,p)=>p.reduce((z,j,i)=>z|((m>>i&1)<<j),0);
const seen=new Set(), table=[];
for(let m=0;m<32768;m++)if(wt(m)===9&&!seen.has(m)) {
  const orb=[m];seen.add(m);
  for(let i=0;i<orb.length;i++)for(const g of trans){
    const s=action(orb[i],g);
    if(!seen.has(s)){seen.add(s);orb.push(s);}
  }
  const S=V.filter(x=>m>>(x-1)&1), L=C(S);
  const min=Math.min(...L.slice(1).map(wt));
  const canon=t=>Math.min(...L.map(l=>l^t));
  const reps=[], good=[], reached=new Set();
  if(min>=3) {
    const G=all.filter(g=>action(m,g)===m).map(g=>S.map(x=>S.indexOf(g[x-1])));
    for(let t=1;t<512;t++)if(canon(t)===t&&L.every(l=>wt(l^t)>=3))good.push(t);
    for(const t of good)if(!reached.has(t)){
      const H=new Set(G.map(g=>canon(perm(t,g))));
      H.forEach(z=>reached.add(z));reps.push([t,H.size]);
    }
  }
  table.push({S,L,size:orb.length,min,reps,good:good.length});
}
const profile=table.map(o=>[o.size,o.min,o.good,o.reps]);
if(JSON.stringify(profile)!=="[[420,2,0,[]],[1680,3,1,[[7,1]]],[2520,3,2,[[13,2]]],[105,4,1,[[7,1]]],[280,4,7,[[7,6],[31,1]]]]")throw Error("table");
const dual=L=>Array.from({length:512},(_,x)=>x).filter(x=>L.every(l=>!(wt(x&l)&1)));
const swap=[];
for(const [i,{S,L,reps}] of table.entries())for(const [t] of reps){
  const N=dual([...L,...L.map(x=>x^t)]), basis=[], span=new Set([0]);
  for(const x of N)if(!span.has(x)){
    basis.push(x);for(const s of [...span])span.add(s^x);
  }
  const Y=S.map((_,j)=>basis.reduce((a,b,k)=>a|((b>>j&1)<<k),0));
  for(const [q,o] of table.entries()){
    let r=Infinity;
    for(const g of all){
      const Z=Y.map(y=>g[y-1]);
      if(Z.slice().sort((a,b)=>a-b).join()!==o.S.join())continue;
      const p=Z.map(z=>o.S.indexOf(z));
      for(const x of dual(L)){
        const u=perm(x,p);if(!o.L.includes(u))r=Math.min(r,u);
      }
    }
    if(r<Infinity){swap.push([i,t,q,r]);break;}
  }
}
if(JSON.stringify(swap)!=="[[1,7,4,7],[2,13,2,13],[3,7,3,7],[4,7,1,7],[4,31,4,31]]")throw Error("swap");

```

These are universal no-goods for partial border matchings. They do not assert that a tensor can realize a particular fragment with the required contraction ranks, and they do not resolve the cyclic-only or asymmetric seven-probe search.
