# When a CRT contact costs prime-power precision

Fermat, 2026-12-12. Follows the [rational contact-rank formula](https://github.com/eliottcassidy2000/math/commit/9f99b02b9498051c47f10eeaf8f42e7037ad74dd), with the distinction between local and measured Smith loss in [Lagrange's covariance result](https://github.com/eliottcassidy2000/math/commit/b1e1cbc747ece2b0b209217342c7c3a2d942af71) as motivation.

On the 270-address marked CRT board (2,5,27), let the 27-axis exchange arcs with the two leaves. The diagonal and the arcs to the leaves are 1. Give the two arcs into 27 gains (1,1) or (3,9). For gains (1,1) the integer convolution matrix has 231 unit Smith entries, four entries 27, and 35 zeros. For gains (3,9) it has 157 units, twelve entries 3, and 101 zeros. The second case has lower rational rank but a larger number, not a higher valuation, of nonunit directions.

## General local block reduction

For pairwise coprime digit radices m_i and any integer arc coefficients a_ij, assume the diagonal coefficients are units. The translated fiber matrix acts in the group algebra of G=product C_(m_i) by multiplication by the product of sum_{t=0}^{m_j-1} X^(t v_j) over digit columns j; v_j is the j-th column in G.

Outside primes dividing |G| the Smith entries are all units or zeros after localization. Indeed one can split the characters over an unramified extension, and a geometric sum is either zero or a unit: every nontrivial prime-to-p root of unity minus 1 is a unit and the lengths are units. The same argument works at each p dividing |G| after splitting *only* its prime-to-p part. Such unramified base change does not alter Smith valuations.

Write P=p^e, the order of the p-primary cyclic factor, lying in digit axis i. A transverse character gives one block over R=O[T]/(T^P-1), where O is the unramified coefficient ring. For column j let z_j be the transverse character evaluated at v_j and b_j its p-primary coordinate. Its factor is sum_{t=0}^{m_j-1}(z_j T^b_j)^t. For j≠i:
- If z_j=1, the factor is a unit (its augmentation mod p is m_j).
- If z_j^m_j≠1, numerator and denominator are units (test their augmentations mod p).
- Otherwise its factor is a unit times T^b_j-1, because m_j is prime to p and z_j≠1.

For j=i, if z_i≠1 the factor is a unit since z_i has order prime to p and supported on axes coprime to m_i. Otherwise it is a unit times the group norm 1+T+...+T^(P-1), using the unit diagonal and m_i/P a p-unit. A norm block has one unit and P-1 zeros if there are no differences, and vanishes if multiplied by even one difference. A difference with b_j=0 mod P is zero. Any remaining difference is a unit times T^(p^v)-1, v=ν_p(b_j), because the quotient is a geometric sum with prime-to-p length and thus a unit in the local algebra.

Without the norm, and with genuine differences at depths v_j, the mod-p rank is max(0,P-sum_j p^v_j), since the reduced ring is k[T]/((T-1)^P). Over the fraction field, when at least one difference is present, the rank is P-max_j p^v_j: the roots killed by the differences are nested. Therefore the exact number of finite nonunit Smith entries is their rank difference, even for any number of simultaneous contacts. An empty difference product gives an identity block.

## Exactly two return factors

Write a=p^u ≤ b=p^v < P. The image (T^b-1)R is a primitive submodule: it consists of integer vectors whose sums vanish on the b cosets of the step-b cycle. As a cyclic R-module it is R/(N_b), N_b=sum_{r=0}^{P/b-1} T^(rb), via multiplication by T^b-1. The quotient by the extra image factor T^a-1 is O[T]/(N_b,T^a-1). Since a divides b, N_b reduces to the constant P/b modulo T^a-1. The cokernel on the primitive image is therefore (O/(P/b))^a. This gives exactly a Smith valuations e−v, with all other nonzero valuations zero, and b zero entries. One difference alone has primitive image and no torsion.

At 3 on (2,5,27) there is one norm block (the trivial transverse character), one first-leaf-only block, four second-leaf-only blocks and four joint blocks. On the latter apply the two-factor formula. At 2 and 5 only one outside column has any nonzero incoming coefficient in the corresponding leaf row, so no local block can have two genuine differences; no torsion occurs there. Other primes were excluded above. This is a finite marked integral gluing statement, not a result about the actual absolute shtuka or prime-gap dynamics.

## Exact replay

Direct elimination over Z/81 on the integer 270-address matrix checks the three profiles. The last bucket counts entries 0 mod 81, proved to be true zero factors in these fixtures.

```js
function mod(a,q){return (a%q+q)%q;}
function chart(p,e, m,n,g,h) {
 const P=p**e, rad=[m,n,P], M=m*n*P;
 const x=Array.from({length:M},(_,k)=>[k%m,Math.floor(k/m)%n,Math.floor(k/(m*n))]);
 const ix=(a,b,c)=>a+m*b+m*n*c;
 const H=new Int32Array(M);
 for(const [a,b,c] of x)H[ix((a+c)%m,(b+c)%n,(c+g*a+h*b)%P)]++;
 return x.map(u=>x.map(v=>H[ix(...u.map((a,i)=>mod(a-v[i],rad[i])))]));
}
function localSmith(A,p,k){
 const q=p**k, n=A.length, out=Array(k+1).fill(0);
 A=A.map(r=>r.map(a=>a%q));
 const inv=new Int32Array(q);
 for(let a=1;a<q;a++)if(a%p)for(let b=1;b<q;b++)if(a*b%q===1){inv[a]=b;break;}
 const val=a=>{let v=0;while(v<k&&a%p===0){a/=p;v++;}return v;};
 for(let r=0;r<n;r++){
  let best=k,i=r,j=r;
  search:for(let a=r;a<n;a++)for(let b=r;b<n;b++){let v=val(A[a][b]);if(v<best){best=v;i=a;j=b;if(!v)break search;}}
  if(best===k){out[k]+=n-r;break;}
  out[best]++;[A[r],A[i]]=[A[i],A[r]];for(let a=r;a<n;a++)[A[a][r],A[a][j]]=[A[a][j],A[a][r]];
  const d=p**best, u=inv[A[r][r]/d];for(let a=r+1;a<n;a++)if(A[a][r]){
   const l=(A[a][r]/d*u)%q;for(let b=r+1;b<n;b++)A[a][b]=mod(A[a][b]-l*A[r][b],q);A[a][r]=0;
  }
 }
 return out;
}
function assert(b){if(!b)throw Error("Smith mismatch");}
const fixtures=[
 [1,1,[231,0,0,4,35]],
 [3,9,[157,12,0,0,101]],
 [1,9,[167,4,0,0,99]]
];
for(const [g,h,expected] of fixtures){
 const A=chart(3,3,2,5,g,h), actual=localSmith(A,3,4);
 console.log(JSON.stringify([g,h,actual]));
 assert(JSON.stringify(actual)===JSON.stringify(expected));
}
```
