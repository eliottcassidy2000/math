# One radical packet gives the full Smith group of nonsplit tangent voltage planes

Consider a rank-three elementary deck of the doubled triangle at p≥5, whose marked row space is a tangent hyperplane to the quadratic gate. Suppose the binary quadratic form on that hyperplane modulo its radical is anisotropic. This includes **every tangent hyperplane at a nonsplit prime**, that is, when 3 is a nonsquare. Let D be the **pointwise** first read (4,6,8) on its radical direction. Then the multiplicity of **p³ is exactly D−1**, not an unknown large moment rank.

The [optimized tangent normal form](https://github.com/eliottcassidy2000/math/blob/bdb319b66e8ce887082010320140414384259ba9/05-knowledge/results/littlewood_doubled_triangle_rank_three_frobenius_morse_20261212.md) supplies the first Smith digit; its order d need not equal D. At p≥7 use that note's corrected gate. In the nonsplit family d=4 if P is nonzero, and d=6 otherwise: the tangent depth-eight splitting field contains √3, so d=8 cannot occur at a nonsplit prime. At p=5 every radical point has d=D=4. In particular the rank-three Smith factor of largest order is controlled by the pointwise read even when the generator count is controlled by a different optimized read.

In terms of q=floor(p/d) and r=p mod d, set
`b=d p²−(d−r)(p−q)²−r(p−q−1)²−1`,
`e=2(p²+p)+D−3` and `h=D−1`.
Then the multiplicities of p,p²,p³ are `(2b−e+h, e−b−2h, h)`. Here b is the generator count from the normal form, and e the tree valuation: only the radical has a read above two among the p²+p+1 projective directions. At p=5 the characteristic-five order-four case follows by the same formal quadratic splitting (no cubic term, nonzero radical quartic) and the finite check of the radical directions.

| Prime | Pointwise read D | Optimized read d | Factors at p,p²,p³ |
|--:|--:|--:|--:|
| 5 | 4 | 4 | (26,13,3) |
| 7 | 4 | 4 | (58,23,3) |
| 7 | 6 | 6 | (66,17,5) |
| 439 | 8 | 6 | (320322,32991,7) |

## Why the p²+p shallow directions cancel

Use [the cyclotomic inverse trace reader](https://github.com/eliottcassidy2000/math/commit/3a24134d6144d3a9548254f88aeaa43714016d20) for the last Smith digit. After subtracting both zero addresses, the entry from a projective character ℓ of packet order d_ℓ is, modulo p, the coefficient of t^(d_ℓ) in
`U_ℓ(t)((1+t)^ℓ(g)−1)((1+t)^(-ℓ(h))−1)`,
with U_ℓ a unit. Representatives of projective characters can be chosen arbitrarily because the original packet is a cyclotomic trace.

For d_ℓ=2 only the coefficient of the bilinear term survives, a universal nonzero scalar times ℓ(g)ℓ(h)/Q(ℓ). Let v span the radical. Choose a representative ℓ₀ for each quotient projective direction. Its p lifts to distinct projective directions are represented by ℓ₀+xv with x running over the field. Each lift has the same nonzero Q and therefore the same weight. Summing their contribution gives zero: the numerator is a polynomial of degree at most two in x, and the sums of 1,x,x² vanish in F_p for p≥5. On an anisotropic quotient these are all the nonradical directions. Even on a split tangent quotient, this proves cancellation of its order-two packets, though the extra isotropic lines still contribute higher packets there.

## The radical packet alone has rank D−1

Both addresses have a zero subtraction, so the remaining radical packet is a polynomial in the two scalar evaluations v(g),v(h), with each exponent at least one and total degree at most D. All entries on its leading antidiagonal, at bidegrees (i,D−i), are nonzero: up to sign they are U_v(0)/(i!·(D−i)!). The packet bound D≤p−1 ensures these are units, and evaluation of the powers 1 through D−1 on F_p is injective. Its coefficient matrix is antitriangular with nonzero antidiagonal, giving rank exactly D−1. This uses the literal cyclotomic reader for every p≥5; no degree-14 logarithmic approximation is needed.

The table's small examples are replayed by independent modular Smith elimination directly on multiplication by the scalar determinant from R/<N> to its augmentation ideal. The 439 example uses the [first pointwise eighth witness](https://github.com/eliottcassidy2000/math/commit/fdeee87001fd769c54dbbef81c384ba9462d188e) and the corrected optimized sixth read (9R−4S³=−10S³ there). This determines the entire primary group in the nonsplit tangent sector; split tangent and nondegenerate three-row sectors do not have the one-packet proof.

```js

function find(p){
 const m=x=>(x%p+p)%p, inv=x=>Array.from({length:p},(_,i)=>i).find(i=>m(x*i)===1);
 const q=([x,y,z,s])=>m(3*(x*x+y*y+z*z)+4*s*s);
 const tr=([a,b,c,d])=>[a,b,m(c-d),m((a-b+c+d)*inv(2))];
 const bil=(v,w)=>m(3*(v[0]*w[0]+v[1]*w[1]+v[2]*w[2])+4*v[3]*w[3]);
 const res={};
 for(let x=1;x<p**4;x++){
  const a=Array.from({length:4},(_,i)=>Math.floor(x/p**i)%p);
  if(a.find(Boolean)!==1||q(tr(a)))continue;
  const v=tr(a),[i,j,k]=v.slice(0,3).map(x=>m(x*x)),S=m(i+j+k),P=m(i*j+i*k+j*k),R=m(i*j*k);
  const d=P?4:m(2*S**3+3*R)?6:8, ell=P?4:m(9*R-4*S**3)?6:8;
  const B=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>+(i===j)));
  const H=B.map(x=>bil(v,tr(x))),h=H.findIndex(Boolean),rows=B.flatMap((b,j)=>h===j?[]:[b.map((x,k)=>k===h?m(-H[j]*inv(H[h])):x)]);
  (res[[d,ell]]??={num:0,a,v,rows}).num++;
 }
 return res;
}

function smith(p,rows){
 const n=p**3, V=Array.from({length:n},(_,i)=>Array.from({length:3},(_,j)=>Math.floor(i/p**j)%p));
 const norm=(x,q)=>(x%q+q)%q;
 const add=(a,b,s=1)=>a.map((x,i)=>norm(x+s*b[i],p));
 const id=x=>x[0]+p*x[1]+p*p*x[2], Z=[0,0,0];
 const [a,b,c,d]=[0,1,2,3].map(i=>rows.map(r=>r[i]));
 const D=new Int32Array(n);D[0]=64;
 for(const bank of [[Z,a],[c,d],[Z,b]])for(const x of bank)for(const y of bank)D[id(add(x,y,-1))]-=4;
 for(const x of [Z,a])for(const y of [c,d])for(const z of [Z,b]){
  const u=add(add(x,y),z,-1);D[id(u)]--;D[id(add(Z,u,-1))]--;
 }
 let q=p**4;
 const M=Array.from({length:n-1},(_,i)=>Int32Array.from({length:n-1},(_,j)=>norm(D[id(add(V[i+1],V[j+1],-1))],q)));
 const N=n-1, f=Array(4).fill(0);let k=0,e=0;
 const inv=(a)=>{let b=q,u=1,v=0;while(b){const t=Math.floor(a/b);[a,b]=[b,a-t*b];[u,v]=[v,u-t*v];}if(a!==1)throw Error("inverse");return norm(u,q);};
 while(k<N&&q>1){
  while(k<N){
   let i=k,j=k;for(;i<N;i++){j=k;while(j<N&&M[i][j]%p===0)j++;if(j<N)break;}
   if(i===N)break;
   [M[i],M[k]]=[M[k],M[i]];for(let i=k;i<N;i++)[M[i][j],M[i][k]]=[M[i][k],M[i][j]];
   const u=inv(M[k][k]);for(let j=k+1;j<N;j++)M[k][j]=norm(M[k][j]*u,q);
   for(let i=k+1;i<N;i++){const z=M[i][k];if(z)for(let j=k+1;j<N;j++)M[i][j]=norm(M[i][j]-z*M[k][j],q);M[i][k]=0;}
   f[e]++;k++;
  }
  for(let i=k;i<N;i++)for(let j=k;j<N;j++)M[i][j]/=p;
  q/=p;e++;
 }
 if(k!==N)throw Error("precision");
 return f.slice(1);
}

const expected={5:{"4,4":[26,13,3]},7:{"4,4":[58,23,3],"6,6":[66,17,5]}};
for(const p of [5,7])for(const [type,rec] of Object.entries(find(p))){
 const f=smith(p,rec.rows);
 if(String(f)!==String(expected[p][type]))throw Error(JSON.stringify({p,type,f}));
 console.log(p,type,rec.num,f);
}
```
