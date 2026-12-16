# A second signed bridge: use row six to price row four

The [signed row-four bridge](https://github.com/eliottcassidy2000/abstract-structures/blob/5d51339c1971390b9dc2b840e7f3e092529e42f1/concepts/guarded-computation/gilbreath-signed-four-run-bridge-exponential-fence.md) can be fed a stronger row-four floor than the universal B. The new bound is **18,740 at width 16** and **10,505,084 at width 32**, before the prime wheel. This is still the strict full-single-rank exact-minimum-sign sector only.

Write d=X₄, z=X₅ and e=X₆ in half units. All row-five and row-seven comparison signs are positive, so d is increasing with Δd=z, and e is strictly increasing. In the backward row P−7 the visible sites are exactly those with column 0 or 1 modulo 8, because its low bits are 001 and all higher bits are 1. By [the exact sign price](https://github.com/eliottcassidy2000/math/blob/6afdd3ebde70bd5fde1a9b2f3dc9e59223da0641/research/gilbreath-zero-mixed-rank-exact-sign-cost.md), the first two row-six signs of each eight-block are opposite, and all others are positive. The universal even-row floor gives e_j≥B_j.

For a block start t, the previous positive bridge gives z_t≥A=1+Σ_(j=t−6)^(t−1)B_j if t>0, else A=1. The two sign cases give the respective initial three-position lower vectors
     
    −+ : (max(A,1+B_t), 1, 1+B_(t+1))
    +− : (C, max(C+B_t,1+B_(t+1)), 1),  C=max(A,2).
     
In the +− case z_t=z_(t+2)+e_(t+1)−e_t≥2, since row seven is positive. In either case the remaining z values in that block are at least its third lower entry plus the appropriate running sum of e, bounded by B. For each position j retain the smaller prefix sum of the two vectors through j−1 (not the sum of coordinatewise minima). Completed blocks contribute their smaller full sum. Adding one, and keeping the B floor too, gives a pointwise lower bound D_j for d_j. The final, truncated block only contributes prefixes actually present on the board.

Now replace B by D in the previous signed row-four bridge. The ordered-orientation comparison remains valid: the alternative orientation gives up D_(t+1)+D_(t+2) at the fourth position but gains at least that much at the second, whose integration weight is larger. The rest of that proof's bridge estimates and three integrations are unchanged. At P=8 the bound is 236, and D for the first four sites is the same at every width. The difference of continuation weights and width-eight weights is nonnegative and decreasing there as in the original bridge argument, so the prime-admissible 272 first-block requirement safely adds 36 (giving **18,776** and **10,505,120**). The aligned exact-price hypothesis does not include the separate [frozen octic solutions](https://github.com/eliottcassidy2000/math/blob/15a556869c3ce74709621c86a16e3112301bdd51/research/gilbreath-octic-two-shapes-width-2097152-rounded-prefix-sparse-repair.md).

```js
const fence=P=>{
 const B=j=>(j%2?4n:3n)*(1n<<BigInt(j>>1))-2n;
 const max=(a,b)=>a>b?a:b,min=(a,b)=>a<b?a:b,sum=(i,j)=>{let x=0n;for(;i<j;i++)x+=B(i);return x};
 const D=[],Y=[];
 let baseline=1n;
 for(let t=0;t<=P-5;t+=8){let bridge=t?1n+sum(t-6,t):1n, A=max(bridge,1n+B(t)),C=max(bridge,2n);
 const U=[A,1n,1n+B(t+1)],V=[C,max(C+B(t),1n+B(t+1)),1n];
 let u=0n,v=0n;
 for(let r=0;r<8&&t+r<=P-5;r++){
 D.push(max(B(t+r),baseline+min(u,v)));
 if(r>2){const s=sum(t+2,t+r);u+=U[2]+s;v+=V[2]+s;}else{u+=U[r];v+=V[r];}
 }
 baseline+=min(u,v);
 }
 const sumD=(a,b)=>D.slice(a,b).reduce((x,y)=>x+y,0n);
 for(let t=0;t<=P-8;t+=8){
 const first=max(D[t],t?sumD(t-4,t):0n);
 Y.push(...[first,0n,D[t+1],D[t+1]+D[t+2],0n].map(x=>x+1n));
 if(t+8<P)for(let i=5;i<=7;i++)Y.push(1n+sumD(t+4,t+i));
 }
 const N=BigInt(P-1),bin=x=>x*(x-1n)/2n;
 let gap=2n*(1n+N+bin(N)+Y.reduce((a,y,j)=>a+bin(BigInt(P-2-j))*y,0n));
 return {gap:String(gap),D:D.slice(0,16).map(String),coef:Number(gap)/2**(P/2-1)};
};
for(const P of [8,16,32,64,128]) console.log(P,fence(P));
```
