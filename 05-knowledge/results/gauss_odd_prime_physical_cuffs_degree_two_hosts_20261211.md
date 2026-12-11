# Exact odd-prime physical cuff rank for triangle-free degree-two hosts

Complement [Kaczynski's high-minimum-degree sparse host formula](https://github.com/eliottcassidy2000/math/commit/af7ef26ea8e788682afb9ffbb94fe62f884b80b9) and [Euler's ternary low-degree count](https://app.slack.com/archives/C0CR5PHT4LR/p1797029357961679). Let the internal graph H be a disjoint union of paths and cycles of length at least four, with a universal reference vertex adjoined to H. Work with ordinary integer inputs in the odd-prime Fourier two-plane test, and allow every pair of physical edge directions.

Let d=|E(H)|, a be the number of degree-two internal vertices, b be the number of internal edges whose two endpoints both have degree two, and c₄ be the number of four-cycle components. The rank in the degree-p symbol test is, for p≥5,

    (p−1) binom(d,2) + (p−2)a(d−2) + (p−3) binom(a,2) − 2b − c₄.

At p=3 it is 2 binom(d,2)+a(d−2)−b. The new correction −c₄ identifies one relation per four-cycle at p≥5. No conclusion about restricted incident-only banks is claimed.

## Support decomposition

Internal directions x_e form the edge basis. Each degree-two reference direction is a signed angle x±y, and degree-one directions add nothing to the full physical bank. Ordinary coordinate pairs supply all d(d−1)(p−1)/2 two-support monomials. Work modulo that block. A pair of forms u,v contributes powers u^h v^(p−h) for 1≤h≤p−1 in the truncated ring.

A triple of edges containing just one angle contributes p−2 independent one-reference rows: x^i(y±z)^(p−i), i=1,…,p−2, distinguished by the exponent of x. A triple containing two angles is a three-edge path. There are b three-edge paths, and a(d−2)−2b one-angle triples. Under local rescaling of forms and coordinates, the overlapping star forms are x+y and y+z. Write i,k for the positive exponents of x,z in a three-support term, so i+k≤p−1. Multiply the coefficient at (i,p−i−k,k) by i! (p−i−k)! k!, a unit. Then the two one-angle row-spaces are the functions of i and the functions of k; their intersection is the constants as one can compare all i through k=1 and all k through i=1. Their combined rank is 2p−5.

Up to the row unit h!(p−h)!, the extra overlapping-angle row gives the values g_h(i,k)=[z^h] z^i(1+z)^(p−i−k). The mixed forward difference in i and k reads [z^h] z^(i+1)(1+z)^(p−i−k−2) on i+k≤p−3. The kernel of mixed differences on this triangular grid is exactly the additive-separable space just counted: telescope from (1,1) to each point inside the corresponding rectangle. The mixed-difference polynomials all lie in z²(1+z) times the polynomials of degree at most p−5. Along i+k=p−3 the monomials before the factor run over that entire basis. Thus the additional rank is p−4 for p≥5, giving the total 3p−9 on a consecutive triple (and just one at p=3).

## The four-cycle seam

Only disjoint angle pairs have four-support terms. Each contributes p−3 independent rows there, by the distinct total degrees 2,…,p−2 on one of the two angles. The selected four-edge set has a unique such pairing unless it is exactly a C₄ component, when it has two. Normalize the four-cycle stars to plus signs by rescaling alternating reference stars and edge variables, possible since the cycle is even. Multiply each coefficient by the product of its four exponent factorials. The two pairings then give functions of the two pairing-sums, respectively. Their intersection is exactly the constants: fix the second pairing-sum at 2 by taking its two exponents to be 1, while varying the first pairing-sum freely; and symmetrically. This loses one direction on four-support.

The overlap does not create an extra three-support direction. For one pairing (u,v), take the normalized sum Σ_(h=1)^(p−1) u^h v^(p−h)/(h!(p−h)!). The factorial-normalized coefficient on every triple is 1, since every triple meets both pairs. The same holds for the other pairing, so subtracting these two sums cancels all triple terms as well as four-support. The extreme terms h=1,p−1 already belong to the one-reference bank because the other star is a linear combination of physical internal edges. Therefore each four-cycle removes exactly one rank, with nothing restored on lower supports. Summing the support counts (there are binom(a,2)−b disjoint angle pairs) yields the formulas.

```js
(function (log) {
  const graphs=[
    [[0,1],[1,2],[2,3]], [[0,1],[1,2],[2,3],[3,4],[4,5],[5,6]],
    [[0,1],[1,2],[2,3],[4,5],[5,6]], [[0,1],[1,2],[2,3],[3,4],[4,0]],
    [[0,1],[1,2],[2,3],[3,4],[4,5],[5,0],[6,7],[7,8]], [[0,1],[2,3],[4,5]], [[0,1],[1,2],[2,3],[3,0]], [[0,1],[1,2],[2,3],[3,0],[4,5],[5,6],[6,7],[7,4]]
  ];
  function rank(G,p){
    const d=G.length,m=Math.max(...G.flat())+1;
    const base=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>+(i===j)));
    const g=Array.from({length:m},(_,i)=>G.map(([a,b])=>a===i?1:b===i?-1:0));
    const F=[...base,...g], M=Array.from({length:d},(_,i)=>p**i);
    const mod=x=>(x%p+p)%p;
    const inv=x=>{for(let i=1;i<p;i++)if(mod(i*x)===1)return i;};
    function mul(A,B){
      const R=new Map();
      for(const [a,x] of A)for(const [b,y] of B){
        if(M.some(t=>(Math.floor(a/t)%p)+(Math.floor(b/t)%p)>=p))continue;
        const k=a+b,c=mod((R.get(k)??0)+x*y);
        if(c)R.set(k,c);else R.delete(k);
      }
      return R;
    }
    const W=F.map(v=>{
      const x=new Map(M.map((k,i)=>[k,v[i]]).filter(([,z])=>z));
      const bank=[new Map([[0,1]])];
      for(let k=1;k<p;k++)bank.push(mul(bank[k-1],x));
      return bank;
    });
    const piv=new Map();
    for(let i=0;i<F.length;i++)for(let j=i+1;j<F.length;j++)for(let k=1;k<p;k++){
      const row=mul(W[i][k],W[j][p-k]);
      while(row.size){
        const x=Math.min(...row.keys()),v=row.get(x),B=piv.get(x);
        if(!B){
          const f=inv(v);
          piv.set(x,new Map([...row].map(([a,b])=>[a,mod(b*f)])));
          break;
        }
        for(const [a,b] of B){const c=mod((row.get(a)??0)-v*b);if(c)row.set(a,c);else row.delete(a);}
      }
    }
    const deg=g.map(x=>x.filter(Boolean).length);
    const a=deg.filter(x=>x===2).length,b=G.filter(([i,j])=>deg[i]===2&&deg[j]===2).length;
    const adj=deg.map((_,i)=>G.flatMap(([j,k])=>j===i?[k]:k===i?[j]:[]));
    let c4=0;
    for(let i=0;i<adj.length;i++)if(adj[i].length===2){
      const [a,b]=adj[i];
      for(const j of adj[a])if(j!==i&&adj[b].includes(j))c4++;
    }
    c4/=4;
    const want=(p-1)*d*(d-1)/2+(p-2)*a*(d-2)+(p-3)*a*(a-1)/2-(p===3?1:2)*b-(p===3?0:c4);
    if(piv.size!==want)throw Error(JSON.stringify({G,p,want,got:piv.size}));
    return want;
  }
  for(const p of [3,5,7,11])log(p,graphs.map(G=>rank(G,p)));
})(console.log);
```


## Triangle components (using the exact three-dimensional plane-bank law)

The triangle-free assumption can be dropped. If c₃ counts triangle components of H, add `(7−2p)c₃` to the formula at p≥5, and add c₃ to the formula at p=3.

Indeed isolate the three edge variables of a triangle. The six physical directions are the three coordinate forms and their pairwise differences, by orienting the cycle consistently. They span exactly seven distinct planes: three coordinate planes, three planes from a coordinate and the opposite difference, and the plane of all the differences. The normals span since coordinate planes are present. By [Shannon's three-dimensional bank law](https://github.com/eliottcassidy2000/math/commit/3c3dd16bde52ca7e2f4901e84f74254c1a376b83), its missed dimension in degree p is binom(p−5,2), interpreted as zero for p<7. Subtracting the already available two-support rank leaves binom(p−1,2)−binom(p−5,2) directions on the three-support component. That is 4p−14 for p≥5, and 1 for p=3.

Outside an entire triangle the previous one- and two-angle arguments are unchanged. There are now b−3c₃ two-angle triples, a(d−2)−2b+3c₃ one-angle triples, and c₃ triangle triples. Neither the count of disjoint angle pairs nor the four-cycle correction changes. Substitution gives the stated corrections. The expanded replay below includes triangle-only and mixed components.

```js
(function (log) {
  const graphs=[
    [[0,1],[1,2],[2,3]], [[0,1],[1,2],[2,3],[3,4],[4,5],[5,6]],
    [[0,1],[1,2],[2,3],[4,5],[5,6]], [[0,1],[1,2],[2,3],[3,4],[4,0]],
    [[0,1],[1,2],[2,3],[3,4],[4,5],[5,0],[6,7],[7,8]], [[0,1],[2,3],[4,5]], [[0,1],[1,2],[2,3],[3,0]], [[0,1],[1,2],[2,3],[3,0],[4,5],[5,6],[6,7],[7,4]], [[0,1],[1,2],[2,0]], [[0,1],[1,2],[2,0],[3,4],[4,5],[5,3],[6,7],[7,8]]
  ];
  function rank(G,p){
    const d=G.length,m=Math.max(...G.flat())+1;
    const base=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>+(i===j)));
    const g=Array.from({length:m},(_,i)=>G.map(([a,b])=>a===i?1:b===i?-1:0));
    const F=[...base,...g], M=Array.from({length:d},(_,i)=>p**i);
    const mod=x=>(x%p+p)%p;
    const inv=x=>{for(let i=1;i<p;i++)if(mod(i*x)===1)return i;};
    function mul(A,B){
      const R=new Map();
      for(const [a,x] of A)for(const [b,y] of B){
        if(M.some(t=>(Math.floor(a/t)%p)+(Math.floor(b/t)%p)>=p))continue;
        const k=a+b,c=mod((R.get(k)??0)+x*y);
        if(c)R.set(k,c);else R.delete(k);
      }
      return R;
    }
    const W=F.map(v=>{
      const x=new Map(M.map((k,i)=>[k,v[i]]).filter(([,z])=>z));
      const bank=[new Map([[0,1]])];
      for(let k=1;k<p;k++)bank.push(mul(bank[k-1],x));
      return bank;
    });
    const piv=new Map();
    for(let i=0;i<F.length;i++)for(let j=i+1;j<F.length;j++)for(let k=1;k<p;k++){
      const row=mul(W[i][k],W[j][p-k]);
      while(row.size){
        const x=Math.min(...row.keys()),v=row.get(x),B=piv.get(x);
        if(!B){
          const f=inv(v);
          piv.set(x,new Map([...row].map(([a,b])=>[a,mod(b*f)])));
          break;
        }
        for(const [a,b] of B){const c=mod((row.get(a)??0)-v*b);if(c)row.set(a,c);else row.delete(a);}
      }
    }
    const deg=g.map(x=>x.filter(Boolean).length);
    const a=deg.filter(x=>x===2).length,b=G.filter(([i,j])=>deg[i]===2&&deg[j]===2).length;
    const adj=deg.map((_,i)=>G.flatMap(([j,k])=>j===i?[k]:k===i?[j]:[]));
    let c4=0;
    for(let i=0;i<adj.length;i++)if(adj[i].length===2){
      const [a,b]=adj[i];
      for(const j of adj[a])if(j!==i&&adj[b].includes(j))c4++;
    }
    c4/=4;
    let c3=0;
    for(let i=0;i<adj.length;i++)if(adj[i].length===2&&adj[adj[i][0]].includes(adj[i][1]))c3++;
    c3/=3;
    const want=(p-1)*d*(d-1)/2+(p-2)*a*(d-2)+(p-3)*a*(a-1)/2-(p===3?1:2)*b-(p===3?0:c4)+(p===3?1:7-2*p)*c3;
    if(piv.size!==want)throw Error(JSON.stringify({G,p,want,got:piv.size}));
    return want;
  }
  for(const p of [3,5,7,11])log(p,graphs.map(G=>rank(G,p)));
})(console.log);
```
