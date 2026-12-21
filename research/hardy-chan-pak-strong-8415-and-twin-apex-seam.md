# Strong representatives for 2,149 and 8,415; an exact twin-apex seam

[The complete one-apex gap chart](https://github.com/eliottcassidy2000/math/blob/521894a110ccb23a0da515ef348b7c907b387a1b/research/chan-pak-all-one-apex-width-gap-complete-census.md) and [Euler's product 8,415](https://github.com/eliottcassidy2000/math/blob/70e644a2c4fe7dcaa0c0706007c44c3575c05085/research/euler-chan-pak-two-apex-product-gap-hits.md) give exact finite targets. The same 8,415 count also has a **strong** representative. These are finite separations, not a spectrum theorem.

Chain vertices are 0,...,m−1 in forward order, with apexes a=m, b=m+1 and a→b. Bit 0 of the word's digit says a beats that vertex, bit 1 says b does.

| r | count | attachment word | strong cycle |
|---:|---:|---|---|
| 5 | 2149 | 23330221 | 0,1,2,3,4,5,6,8,7,9,0 |
| 6 | 8415 | 2230111032 | 0,1,...,11,0 |
| 8 | 132221 | 300330000300 | 0,1,...,13,0 |

All three are strictly inside their respective gaps. Direct Hamilton subset DP, independent of the archived three-run scan used for discovery, gives terminal count vectors below. Scanning **all** x,y,z in the complete chart gives no matches (512, 2048, and 32768 triples respectively). Thus each tournament has minimum feedback vertex set exactly two, and no one-apex tournament of any size shares its count.

## Identical exterior contacts can suffice

For a binary word w, give both apexes identical attachments and keep a→b. Let E and O be the increasing chain subsets with first bit 1 and last bit 0, of even and odd size respectively. Let D be the number of adjacent 10s. Let P_EE and P_EO count ordered disjoint pairs in E×E and E×O. Then

    H_twin = 1 + 4|E| + 2|O| + 4(P_EE + P_EO)
           = 3H_one − 2 + 2D + 4(P_EE + P_EO).

Proof: use the [Grinberg–Stanley odd-cycle collection identity](https://arxiv.org/abs/2307.05569), assigning weight two per directed odd cycle in a vertex-disjoint collection. A cycle using only one apex takes an even chain subset, with two apex choices. A cycle taking a→b consecutively takes an odd chain subset. Otherwise the two apexes split it into disjoint chain runs of opposite parity, both with first bit 1 and last bit 0. Ordered even/odd and odd/even runs give equal counts. Finally two separate odd cycles use an ordered pair in E×E, since the apex names distinguish the two cycles. No chain-only cycle exists. For a fixed pair of endpoints with at least one interior vertex, toggling one interior vertex pairs opposite cardinalities. Thus |E|−|O|=D and H_one=1+2|E|.

For the twin witness w=100110000100, (|E|,|O|,P_EE,P_EO)=(1059,1056,16416,15052). The one-apex count is 2119. It is specifically the disjoint-run seam, not the one-shore counts, that contributes 125872 of the 132221 paths.

Leading 0s and trailing 1s can be deleted as common sources and sinks, even for the twin construction. A reduced word of width m≥3 has |E|≥2^(m−3) from the endpoint pair alone. Hence H_twin≥1+3·2^(m−2) (indeed 3H_one−2), so widths m≥2r+2 are excluded throughout the open gap for r≥5. Exhaustive twin scan up to width 2r+1 showed respectively 1,0,1,3 distinct twin counts hitting the gap at r=5,6,7,8. Only the last scale had a one-apex miss repaired, namely 132221. This is the first repaired scale *in r=5,...,8 for the identical-contact model*, not a minimum over arbitrary two-apex tournaments.

## Independent replay for the three witnesses

```js
for(const [r,expected,s] of [[5,2149,"23330221"],[6,8415,"2230111032"],[8,132221,"300330000300"]]){
 let w=[...s].map(Number),m=w.length,n=m+2,F=(1<<n)-1;
 let e=(i,j)=>i<m?(j<m?i<j:!(w[i]>>(j-m)&1)):(j<m?!!(w[j]>>(i-m)&1):i<j);
 let d=Array.from({length:F+1},()=>new Int32Array(n));
 for(let i=0;i<n;i++)d[1<<i][i]=1;
 for(let t=1;t<=F;t++)for(let i=0;i<n;i++)if(d[t][i])
   for(let j=0;j<n;j++)if(!(t>>j&1)&&e(i,j))d[t|1<<j][j]+=d[t][i];
 let H=d[F].reduce((a,b)=>a+b); if(H!==expected)throw Error("count");
 let N=2**r,M=N/2,R=[0],J=[0];
 if(!(2*N*N+3*N+1<H&&H<2*N*N+9*N/2+1))throw Error("gap");
 for(let x=1;x<M;x++){let u=x>>1;R[x]=R[u]/2+(x&1)*M/2;J[x]=J[u]+(x&1)*Math.ceil(u/2)}
 for(let x=0;x<M;x++)for(let y=0;y<M;y++)for(let z=0;z<2;z++){
   let q=N*N+N*(x-y)-R[x]+R[y]-x*y-J[x]-J[y]-z*(Math.ceil(x/2)+Math.ceil(y/2));
   if(1+2*q===H)throw Error("one-apex hit");
 }
 console.log(H,[...d[F]]);
}
```

Full finite twin scan: enumerate words starting in 1 and ending in 0 for each width 2 through 2r+1; apply the following instance of the [archived bounded-run transfer](../session194/two-apex/PROOF.md). Each nonempty bounded run remembers whether its latest vertex can reach the next apex. The final run remembers only whether it is empty. The middle run may be empty exactly in the a,b order.

```js
function hamTwin(w){let E=0,B=1,G=2, tot=0;for(let direct=0;direct<2;direct++){let D=new Float64Array(18);D[0]=1;for(let x of w){let P=new Float64Array(18);for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<2;k++){let a=(i*3+j)*2+k,v=D[a];if(!v)continue;let t=x?B:G;P[(t*3+j)*2+k]+=v;if(j||x)P[(i*3+t)*2+k]+=v;if(k||x)P[(i*3+j)*2+1]+=v}D=P}for(let i of [E,G])for(let j of direct?[E,G]:[G])for(let k=0;k<2;k++)tot+=D[(i*3+j)*2+k]}return tot}
```
