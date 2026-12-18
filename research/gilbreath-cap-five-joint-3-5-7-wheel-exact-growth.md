# The 3, 5, 7 wheel has exact growth √(2+√2) on the cap-five boundary fiber

For the [cap-five boundary fiber and its joint 3-and-5 wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/43e9404e50ca04b7dff302190f9409a6e078d6f4/abstract-concepts/gilbreath-cap-five-boundary-fiber-mod-three-wheel.md), require one common translate of the half-gap tape to pass the wheels at 3, 5 and 7. The exact exponential growth base (limsup over all widths, attained along all even widths) is

    sqrt(2+sqrt(2)) = 1.847759... .

Only translate 50 mod 105 can attain it. The earlier base was 2 cos(π/9)≈1.879385 for primes 3 and 5 only. The new result is about arithmetic admissibility, not simultaneous primality or consecutiveness.

## Transfer and exact upper bound

Use scaled prime residues (multiply by the inverse of 2) in S=(Z/105)^×. For translation c and current required parity e, an interior height can be e,e+2,e+4. Its destination is x+c+t, which must remain in S. If both consecutive steps are interior, pair them into an integer transition matrix A. Its (x,z) entry counts the choices of the two heights leading from x to z through a legal intermediate vertex. The two parity orderings have identical characteristic polynomials by det(λI−UV)=det(λI−VU).

For odd–even order, exactly two strongly connected blocks have spectral radius at least 17/5. Both occur at c=50. On sorted residues (67,71,73) and (82,86,88,92) they are respectively

    2 1 0                1 1 0 0
    1 2 1                1 2 1 0
    0 1 2                0 1 2 1
                         0 0 1 1

The positive eigenvectors (1,√2,1) and (1,1+√2,1+√2,1) give eigenvalue 2+√2 in both cases. For every other strongly connected block, the replay certifies ||B^j||_∞ < (17/5)^j for some j≤5, using only integer arithmetic. This suffices for an upper bound on exponential growth; initial/terminal restrictions, finite residue choices and a possibly unpaired step cannot increase that base. No assertion of a sharp odd-width rate is needed.

## Exact even-width lower construction

Use c=50. Start at scaled residue 29 and take prefix (3,5,4,1), giving residues (82,32,86,32). Reserve suffix (4,1,0,2) starting at residue 32; it gives (86,32,82,29). Between them use any number u≥0 of even–odd pairs along the block (32,34,38), from 32 back to 32. That block is the same three-state matrix displayed above. Both bordering half-gap differences are 2; from either end the first two internal difference colors are 1 then 3. Thus both ends certify the exact cap-five boundary record regardless of the intervening internal colors, using the existing boundary criterion. Width is 8+2u. Starting from a fixed residue, each distinct two-height choice gives a distinct raw tape. The count of these tapes is exactly the (32,32) entry of the u-th power of that block, of order (2+√2)^u by positivity and aperiodicity. All prescribed translate-50 gaps are positive. This proves sharpness along even widths.

The [regular triangle seam work](https://github.com/eliottcassidy2000/math/blob/23bb5c311d22eda6bce5eef00e784ccff7b68f53/05-knowledge/results/regular_triangle_seam_universal_even_walsh_degree12_20261211.md) makes a related distinction between a read that survives side conditions and one that is visible only before imposing them. Here the actual wheel cuts the entropy of the observer's fiber, but still does not ensure the prime-2 boundary renews after folding.

## Exact upper replay

```js
const result=(()=>{

const M=105, S=Array.from({length:M},(_,i)=>i).filter(i=>i%3&&i%5&&i%7),n=S.length,idx=new Map(S.map((x,i)=>[x,i]));
function pair(c,par){
 return S.map(x=>{const r=Array(n).fill(0);for(let a=par;a<=par+4;a+=2){const y=(x+c+a)%M;if(!idx.has(y))continue;for(let b=1-par;b<=5-par;b+=2){const z=idx.get((y+c+b)%M);if(z!==undefined)r[z]++;}}return r;});
}
function scc(A){
 const adj=A.map(r=>r.flatMap((x,j)=>x?[j]:[]));const reach=adj.map((_,i)=>{let arr=[i],s=new Set(arr);for(let t=0;t<arr.length;t++)for(const j of adj[arr[t]])if(!s.has(j)){s.add(j);arr.push(j);}return s;});
 let rem=new Set(adj.keys()),out=[];for(const i of rem){const comp=[...reach[i]].filter(j=>reach[j].has(i));for(const j of comp)rem.delete(j);out.push(comp);}
 return out;
}

let strict=0,maxj=0,top=[];
for(let c=0;c<M;c++){
 const A=pair(c,1);
 for(const I of scc(A)){
  const B=I.map(i=>I.map(j=>A[i][j])), L=I.map(i=>S[i]);
  if(c===50&&(L.join()==="67,71,73"||L.join()==="82,86,88,92")){top.push({L,B});continue;}
  let v=I.map(()=>1n),A0=B.map(r=>r.map(BigInt)),a=1n,b=1n,found=0;
  for(let j=1;j<=120;j++){
   v=A0.map(r=>r.reduce((s,x,i)=>s+x*v[i],0n));a*=5n;b*=17n;
   if(v.every(x=>x*a<b)){found=j;break;}
  }
  if(!found)throw Error(JSON.stringify({c,L,B}));
  strict++;maxj=Math.max(maxj,found);
 }
}
return {strict,maxj,top};
})();
if(JSON.stringify(result)!=="{\"strict\":2566,\"maxj\":5,\"top\":[{\"L\":[67,71,73],\"B\":[[2,1,0],[1,2,1],[0,1,2]]},{\"L\":[82,86,88,92],\"B\":[[1,1,0,0],[1,2,1,0],[0,1,2,1],[0,0,1,1]]}]}")throw Error("wrong wheel census");
```
