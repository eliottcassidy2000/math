# One regular tournament for all nonzero 27-torsion shifts

[Shannon's simultaneous minimax](./shannon_elliptic27_shared_frobenius_tournament_minimax_20261212.md) gives 169 without degree constraints. For a *regular* tournament on the same 729 vertices, the unrestricted minimax is in **[339,353]**. The upper endpoint is exact for the synchronized paired-column class defined below. This is a common-orientation problem, distinct from choosing a new tournament for each shift.

## Lower bound for all regular tournaments

Write g_k(x,y)=(x+k,-y) on (Z/27)^2. In each column x the 13 pairs {y,-y}, y nonzero, form a matching. Along each such vertical bank let a_j(k) count the positions where its binary sign agrees with its k-shift. Each such agreement is an arc discrepancy. Put a(k)=sum_j a_j(k). These a(k) edges form a matching even across columns. The directed discrepancy graph of two regular orientations is balanced, so every endpoint in that matching needs another discrepancy edge. Hence D_k >= 2a(k). The number of even cycles of g_k is 13 gcd(k,27), always odd. The unordered-pair orbit argument of [the regular single-action bound](./littlewood_regular_tournament_arc_price_elliptic107_20261212.md) thus gives D_k >= 2a(k)+1.

For any odd binary necklace of length 27, averaging the same-sign pairs over nonzero shifts gives at least 13 agreements (with equality exactly at weights 13 and 14). So some nonzero k has a(k)>=169, yielding D_k>=339.

## Upper bound and the synchronized paired-column class

Use only horizontal difference to orient nonvertical edges. Inside each column pair up twelve of the reflection pairs into six four-vertex groups. The final reflection pair and the fixed vertex form a directed triangle. Give each four-vertex group the following tournament: first antipode points forward, second backward, and across the two antipodes the first beats the second only at the position (1,1) in local binary coordinates. Thus the first antipode has one win per vertex inside the group and the second has two. Between groups orient the four complete bipartite pieces in a checkerboard pattern; everyone gets two wins against each other four-vertex group. Against the final triangle, the first antipode beats the two reflectable vertices and loses to the fixed vertex; the second does the opposite. All vertical outdegrees are 13, the triangle vertices included.

For each group put the same binary necklace on both its antipodes: when the necklace has bit 1 in a column, flip both antipodes there. A seventh necklace flips the last antipode in the final triangle. Degrees are unchanged by these columnwise permutations. A shift disagreement contributes four arcs when a four-vertex group's sign agrees with its shift, because simultaneous reversal of its antipodes changes the two internal arcs and two cross arcs. The final triangle contributes three disagreements when its sign agrees. Between groups there are none, by the complete bipartite orientations. Thus the worst-shift cost in this class is exactly max over nonzero k of
```
4 * sum_{j=0}^5 a_j(k) + 3 * a_6(k).
```
The masks in the replay give the costs for shifts 1 through 13:
```
353 353 353 345 353 351 349 351 351 349 351 353 351
```
The opposite shifts have the same costs.

## Why this class cannot reach 351

The sum above has mean at least 351. If its maximum were at most 351, every shift would cost 351 and each necklace would be balanced. Complement each as needed to have exactly 13 ones. Let I_j(k) be the number of simultaneous ones in a necklace and its shift. Then a_j(k)=1+2I_j(k), and the constant equation becomes
```
4 * sum_{j=0}^5 I_j(k) + 3 * I_6(k) = 162.
```
In particular every I_6(k) would be 2 modulo 4. The complete scan of the 20,058,300 weight-13 masks in the replay excludes this for length 27. All shift costs are odd, so the next possible maximum is 353. The scan only rules out lowering the synchronized paired-column construction to 351: it does not close the unrestricted regular gap.

## Exact replay

This checks all 729 degrees and all arcs for all 26 shifts, then exhausts the mask congruence. The random search that suggested masks is not needed for verification.

```js
const masks=[30775112,94549777,118098775,130602006,30945679,92779288,119949643];
const m=27,N=m*m,Y=Array.from({length:m},(_,i)=>i);
const base=Y.map(()=>new Uint8Array(m));
function arc(a,b,s){base[a][b]=+s;base[b][a]=+!s;}
for(let j=0;j<13;j++)arc(2*j,2*j+1,j%2===0);
for(let a=0;a<13;a++)for(let b=a+1;b<13;b++)for(let i=0;i<2;i++)for(let j=0;j<2;j++){
 const same=a%2===0&&b===a+1;
 arc(2*a+i,2*b+j,same?i===1&&j===1:b===12?a%2===0:a%2===b%2);
}
for(let a=0;a<12;a++)for(let i=0;i<2;i++)arc(2*a+i,26,a%2===1);
arc(24,26,false);arc(25,26,true);
function relabel(x,y){
 if(y===26)return y;
 const a=y>>1,r=masks[a===12?6:a>>1];return y^((r>>x)&1);
}
const mod=x=>(x%m+m)%m;
function orient(v,w){
 const x=(v/m)|0,z=(w/m)|0,y=v%m,t=w%m;
 return x!==z?+(mod(z-x)<=13):base[relabel(x,y)][relabel(x,t)];
}
function image(v,k){const x=(v/m)|0,y=v%m;return mod(x+k)*m+(y===26?y:y^1);}
const val=Array(27).fill(0);
for(let v=0;v<N;v++){
 let out=0;for(let w=0;w<N;w++)if(v!==w)out+=orient(v,w);
 if(out!==364)throw Error("degree "+v+" "+out);
 for(let w=v+1;w<N;w++)for(let k=1;k<m;k++)val[k]+=orient(v,w)!==orient(image(v,k),image(w,k));
}
const sig=[353,353,353,345,353,351,349,351,351,349,351,353,351];
if(val.some((d,k)=>k&&d!==sig[Math.min(k,27-k)-1]))throw Error("disagreements "+val);
const all=2**27-1;
const count=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
const rot=(r,k)=>(r>>>k)|((r<<(27-k))&all);
let tested=0;
for(let r=8191;r<=all;){
 if(sig.every((_,i)=>(count(r&rot(r,i+1))&3)===2))throw Error("unexpected mask "+r);
 const c=r&-r,u=r+c;r=u|((r^u)>>> (2+(31-Math.clz32(c))));tested++;
}
if(tested!==20058300)throw Error("incomplete scan");
console.log({val,tested});
```
