# Odd and dyadic factors price one wrong projective reply differently

Keep distinct physical affine-gate masks (no rereads), at divisors of M. To identify one ray while correcting one wrong binary reply, a fixed bank needs distance at least 3. Its sharp **coefficient height**, allowing any number of available masks, is:

- **M=2^k q**, k≥2, q an odd prime: **M/4**.
- **M=p^k q**, k≥2, 3≤p<q both prime: **M/p**.
- **M=pq**, p<q both prime: **q**.

The [mod-12 frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/b676580b078da5b59cc9459237c17e38e0f1a086/research/project03-projective-height-distance-frontier-mod12.md) gives height 3 and 29 reads there. This extends the height side, not the optimal-count result at larger moduli.

## Dyadic lift: one readable child covers the single-error gap

Any primitive full gate labels one cell. On a line with fixed q-coordinate, a pair of bottom dyadic siblings is distinguished only by their two pure leaf masks and their two cell masks. If their parent at modulus M/2 has no primitive representative of height H, neither cell is available at H. The siblings then have distance at most two. The [composite height theorem](https://github.com/eliottcassidy2000/math/blob/93b6c87fe5254634176b390ded898f7ac2a54080/research/project03-affine-projective-height-all-composite-moduli.md) gives such an unavailable parent for any H<M/4.

At H=M/4 every parent is representable. The same integer coefficients are primitive modulo M, since lifting from M/2 introduces no new prime. They pick one of the two children. All primitive masks at proper divisors of M are also available: an even proper divisor is at most M/2 and needs no more than half its value in height, while the only nontrivial odd divisor is q. Bottom dyadic siblings with the same q-coordinate have two pure separators and at least one cell separator. Nonsiblings in the same dyadic tree have four pure separators. If just the q-coordinate changes, the two pure q masks plus their products with the common dyadic parent give four differences. If both coordinates differ, pure masks alone give at least four. This proves the upper bound using the whole height-limited bank.

## Odd factor: two hard siblings survive the same projection

For M=p^k q with odd p<q, keep the q-direction on the first axis and let the p^k-directions be the p−1 nonzero last lifts of that axis. The complete labels have second coordinate of additive order p and are siblings at a fixed q-coordinate. Their cells all require height M/p. At lower height at least two siblings have no available cell, leaving only their two pure separators. The full bank at height M/p has distance four by the [two-factor maximum-distance rule](https://github.com/eliottcassidy2000/abstract-structures/blob/6d4666efec67365ecf5f38dfc57589b408cc9cf4/research/project03-projective-maximum-distance-unique-two-prime-bank.md).

For M=pq, the [semiprime classification](https://github.com/eliottcassidy2000/math/blob/ac247904c73375e61367e2facc4535799ed8f434/research/project03-affine-semiprime-sharp-height-and-extremal-axes.md) supplies p hard cells in the column of the first q-axis. Any two differ on only their pure p masks below height q. Full height again suffices.

No claim is made here for an odd deeper prime larger than the shallow prime, or for the specific Lean rotation.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a), mod=(x,n)=>(x%n+n)%n;
function rays(n){
 const U=Array.from({length:n},(_,u)=>u).filter(u=>gcd(u,n)===1),S=new Set,R=[];
 for(let x=0;x<n;x++)for(let y=0;y<n;y++)if(gcd(gcd(x,y),n)===1&&!S.has(x*n+y)){
  R.push([x,y]);for(const u of U)S.add((x*u%n)*n+y*u%n);
 }return R;
}
function data(n){
 const R=rays(n), rows=new Map;
 for(let d=2;d<=n;d++)if(n%d===0)
 for(let h=1;h<=d/2;h++)for(let a=-h;a<=h;a++)for(const[u,v]of [[h,a],[a,h]])if(gcd(gcd(u,v),d)===1){
  let m=0n;R.forEach(([x,y],i)=>{if((u*x+v*y)%d===0)m|=1n<<BigInt(i);});
  if(!rows.has(m)||rows.get(m)[0]>h)rows.set(m,[h,d,u,v]);
 }
 return {R,rows:[...rows]};
}
function distances(n){
 const {R,rows}=data(n),C=R.map((_,i)=>rows.reduce((m,[r],j)=>r>>BigInt(i)&1n?m|1n<<BigInt(j):m,0n));
 const pairs=C.flatMap((a,i)=>C.slice(i+1).map(b=>a^b)),pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
 const out=[];for(let h=1;h<=Math.max(...rows.map(a=>a[1][0]));h++){
  let w=0n;rows.forEach((a,j)=>{if(a[1][0]<=h)w|=1n<<BigInt(j);});
  out.push([h,pop(w),Math.min(...pairs.map(p=>pop(w&p)))]);
 }return {out,C,pairs,rows};
}
function at(n,h){
 const {R,rows}=data(n),A=rows.filter(x=>x[1][0]<=h).map(x=>x[0]);
 const C=R.map((_,i)=>A.reduce((m,r,j)=>r>>BigInt(i)&1n?m|1n<<BigInt(j):m,0n));
 let d=Infinity;
 for(let i=0;i<C.length;i++)for(let j=0;j<i;j++){let b=C[i]^C[j],w=0;for(;b;b&=b-1n)w++;d=Math.min(d,w);}
 return d;
}
for(const n of [12,20,24,28,40,48,56,88]){
 if(at(n,n/4-1)>=3||at(n,n/4)!==3||at(n,n/2)!==4)throw Error("dyadic height");
}
for(const [p,q] of [[3,5],[3,7],[5,7],[5,11]]){
 const n=p*p*q;if(at(n,n/p-1)>=3||at(n,n/p)!==4)throw Error("odd deep factor");
}

```
