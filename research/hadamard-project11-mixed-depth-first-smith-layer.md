# An exact first Smith layer for mixed translation depths

The [integral translation comparison](https://github.com/eliottcassidy2000/math/blob/f24315154eee2f3c1c2ca6b7450d26f416568d10/research/hadamard-project11-integral-depth-one-translation-smith.md) reduces mixed unit/divisible steps to Delta^u D^v after stripping the forced powers of p and invertible factors. For a single divisible step (v=1), one can compute the multiplicity of the *smallest allowed* Smith valuation at every truncation. This is a depth-one ordinary polynomial calculation, not higher Witt gluing.

Let N be the strict polynomial degree cutoff, u≥0 the number of unit steps, and s≥1 the valuation of the one divisible step. On the one-variable lattice, all Smith factors are at least p^s. If u≥p there are no factors at valuation exactly s. For 0≤u<p, their number is exactly
```
#{(j,e): j≥0, 0≤e<p−u, pj+e<N−u}
 − #{(j,e): j≥0, 0≤e<p−u, p²j+pe<N−u}.
```
In particular at p=2 with one unit and one divisible step this is floor(N/4), not the naive diagonal count from a repeated lowering operation.

## Proof

This multiplicity is the mod-p rank of Delta^u D. Commute D with Delta, so the rank equals the dimension of im(Delta^u) minus its intersection with ker(D). Let z=x^p−x, fixed by translation. Over F_p the basis
```
z^j binom(x,e), j≥0, 0≤e<p
```
is monic up to units with distinct degrees pj+e. Pascal lowers e in each fixed j-block. Thus im(Delta^u) is exactly the intersection of the degree <N−u space with the free F_p[z]-span of the x-basis labels e<p−u. This gives the first count. If u≥p, Pascal is nilpotent of order at most p.

Now ker(D)=F_p[w] for w=x^p. Since w^p−w=z^p, a basis of this kernel is z^(pj) binom(w,e), j≥0, 0≤e<p. In the decomposition over F_p[z] each such element has highest x-label e: use w=x+z and the binomial addition formula. In a nonzero linear combination with largest label e, its coefficient at that x-label is a nonzero polynomial in z^p, since the monomials z^(pj) are independent. Consequently the intersection with the label span truncates **exactly** at e<p−u. Its degree cutoff is p²j+pe<N−u by the same triangular argument. This gives the second count. The new p² rungs are the intersection with the derivative kernel, not a second Witt digit.

## Independent replay

Exact elimination on the ordinary monomial matrices checks 1,540 mixed ranks, including cutoffs above p².

```js
function check(p,N,u){
 const P=Array.from({length:N},()=>Array(N).fill(0));P[0][0]=1;
 for(let i=1;i<N;i++)for(let j=0;j<=i;j++)P[i][j]=((P[i-1][j]||0)+(j?P[i-1][j-1]:0))%p;
 let A=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>j===i+1?j%p:0));
 for(let k=0;k<u;k++)A=A.map((_,i)=>A[i].map((_,j)=>A.reduce((s,r,l)=>l>i?(s+P[l][i]*r[j])%p:s,0)));
 let rank=0;for(let j=0;j<N;j++){let i=rank;while(i<N&&!A[i][j])i++;if(i===N)continue;
  [A[i],A[rank]]=[A[rank],A[i]];
  for(i=rank+1;i<N;i++)if(A[i][j]){const x=A[i][j],y=A[rank][j];
   for(let l=j;l<N;l++)A[i][l]=(y*A[i][l]-x*A[rank][l]+p*p)%p;
  }rank++;
 }
 let want=0;
 for(let e=0;e<p-u;e++)for(let j=0;p*j+e<N-u;j++)want++;
 for(let e=0;e<p-u;e++)for(let j=0;p*p*j+p*e<N-u;j++)want--;
 if(rank!==want)throw Error([p,N,u,rank,want]);
}
let checks=0;
for(const p of [2,3,5,7,11])for(let N=1;N<=55;N++)for(let u=0;u<p;u++){check(p,N,u);checks++;}
console.log(checks);
```
