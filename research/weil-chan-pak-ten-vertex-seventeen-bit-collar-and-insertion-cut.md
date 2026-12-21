# Seventeen collar bits in ten vertices via an exact insertion cut

Extend [Littlewood's eight-vertex / 13-bit collar](https://github.com/eliottcassidy2000/math/blob/922eee0e44b45a47027c0c6f475910d64317bad7/research/littlewood-chan-pak-eight-vertex-modular-collar.md) and [Euler's nine-vertex / 15-bit collar](https://github.com/eliottcassidy2000/math/blob/d0d62f9b8249cfe4ed67da1e8a543071c830da91/research/euler-chan-pak-nine-vertex-fifteen-bit-collar.md). The outgoing row masks

    [574,28,568,240,736,962,647,7,735,138]

give a strong ten-vertex tournament B with **6131 Hamilton paths and 131072=2^17 ordered two-slot covers**. The cycle 0,1,2,3,4,5,8,6,9,7,0 certifies strong connectivity. Trial division certifies 6131 is prime. This improves the certified rate to 1.7 bits per pad vertex, with the usual known odd normalization.

On a core T, append known copies of B in ordinal order and apply the two-vertex strong collar (placing the copies before the core is equivalent for this formula). With r copies its count is 6131^r H(T)+2^(17r)P₂(T). Thus 17r bits are contributed by the pad, plus the valuation guaranteed by the core: at least two further bits for any core of size at least two. Division by the known odd factor is modulo the requested power of two. This is a count-preserving modular construction, not arbitrary prime-count coverage.

## Exact directed cut law for adding a vertex

Use k ordered path slots, empties allowed, and let P_k(T) be the cover count. Write s_i=1 when the new vertex x beats i. Given an old path, the number of positions for inserting x is one plus the number of transitions 1→0 along that path. For a nonempty path this follows by adding its endpoint contributions and its 0→1 transitions, then telescoping; for an empty slot it is one. Thus insertions whose removal still gives an old cover contribute kP_k plus a correction on old arcs i→j crossing from s_i=1 to s_j=0.

There are also covers whose removal breaks a path because its two neighbors do not have the required arc. For a cut arc i→j as above these broken seams run j→x→i. Count both types using a directional register W_k(i,j): split one of the k slots into a left nonempty path ending at i and a right nonempty path starting at j, with k−1 other slots covering the remaining vertices. Do not require i→j in defining W_k. When i→j does hold, W_k(i,j) counts the extra 1→0 transitions in old covers and W_k(j,i) counts the broken seams. Each broken seam is unique to one slot and one pair of endpoints. Hence

    P_k(T+x)=kP_k(T)+Σ_(i→j, s_i=1, s_j=0) (W_k(i,j)+W_k(j,i)).

In particular, the observation map for every new-vertex orientation is one weighted directed cut on the old tournament, with both directions of the *split-slot register* retained. Omitting the second direction drops the broken seams; summing across non-arcs instead double-counts the gluable ones. This is a way to use the [named-cut vs. aggregate-count distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/0c09cb2bb8d7e8dbe7f0ab9057bd68d44b0c098b/abstract-concepts/tate-exchange-and-tournament-splice-bit-cost.md) to search for actual modular pads rather than just to read a completed board.

## Scope of the exact search

The replay first checks 782 cut predictions against independent subset DP. It then evaluates all 2^8·2^9=131,072 labeled two-vertex extensions of the specific published eight-vertex maximizer with row masks [62,28,56,240,224,194,135,7]. Exactly two choices achieve 17 bits: new outgoing-mask pairs (138,479) and (223,138); none exceeds 17 in this extension family. Both have H=6131 and P₂=131072. This is not a census of every ten-vertex tournament.

```js
function mass(b){
 const n=b.length,L=1<<n,F=L-1,end=Array.from({length:L},()=>new Int32Array(n)),start=Array.from({length:L},()=>new Int32Array(n)),h=Array(L).fill(0);h[0]=1;
 for(let i=0;i<n;i++)start[1<<i][i]=end[1<<i][i]=1;
 for(let S=1;S<L;S++)for(let i=0;i<n;i++)if(S>>i&1){
  const I=S^(1<<i);if(I){for(let j=0;j<n;j++)if(I>>j&1){if(b[j]>>i&1)end[S][i]+=end[I][j];else start[S][i]+=start[I][j];}}
  h[S]+=end[S][i];}
 const W=Array.from({length:n},()=>Array(n).fill(0)),J=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j){
   const I=1<<i,K=1<<j,Y=F^I^K;
   for(let U=Y;;U=(U-1)&Y){
     const E=end[U|I][i],V=Y^U; if(E){J[i][j]+=E*start[V|K][j];
     for(let Z=V;;Z=(Z-1)&V){W[i][j]+=2*E*start[Z|K][j]*h[V^Z];if(!Z)break;}}
     if(!U)break;
   }
 }
 return {W,J,H:h[F],P:h.reduce((z,v,s)=>z+v*h[F^s],0)};
}
function orderNext(b,out){const n=b.length;return b.map((v,i)=>v|((!(out>>i&1))<<n)).concat(out);}
function extensions(b){
 const n=b.length,{W,J,H,P}=mass(b);const out=[];
 for(let x=0;x<1<<n;x++){let h=H,p=2*P;
 for(let i=0;i<n;i++)if(x>>i&1)for(let j=0;j<n;j++)if(!(x>>j&1)&&(b[i]>>j&1)){h+=J[i][j]+J[j][i];p+=W[i][j]+W[j][i];}
 let v=0;for(let z=p;z%2===0;z/=2)v++;
 out.push({x,h,p,v});}return out;
}

function direct(b){
 const n=b.length,L=1<<n,F=L-1,D=new Int32Array(L*n),H=new Int32Array(L);
 H[0]=1;for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let S=1;S<L;S++)for(let i=0;i<n;i++)if(D[S*n+i]){
  const count=D[S*n+i];H[S]+=count;
  for(let j=0;j<n;j++)if(!(S>>j&1)&&(b[i]>>j&1))D[(S|1<<j)*n+j]+=count;
 }
 return [H[F],H.reduce((s,h,S)=>s+h*H[F^S],0)];
}

const seed=[62,28,56,240,224,194,135,7], b=[574,28,568,240,736,962,647,7,735,138];
if(JSON.stringify(direct(b))!=="[6131,131072]")throw Error("pad witness");
const cyc=[0,1,2,3,4,5,8,6,9,7,0];
for(let i=1;i<cyc.length;i++)if(!(b[cyc[i-1]]>>cyc[i]&1))throw Error("strong");
for(let p=2;p*p<=6131;p++)if(6131%p===0)throw Error("prime");
let checks=0;for(const c of [[0],[2,0],[2,4,1],seed,orderNext(seed,222)])for(const t of extensions(c)){
 if(JSON.stringify(direct(orderNext(c,t.x)))!==JSON.stringify([t.h,t.p]))throw Error("cut");
 checks++;
}
if(checks!==782)throw Error("check count");
let top=-1, win=[];
for(const a of extensions(seed))for(const z of extensions(orderNext(seed,a.x)))if(z.v>=top){
 if(z.v>top){top=z.v;win=[];}win.push([a.x,z.x,z.h,z.p]);
}
if(top!==17||JSON.stringify(win)!=="[[138,479,6131,131072],[223,138,6131,131072]]")throw Error("extension census");
```
