# Prime-power towers do not change the first nonzero voltage read

Extend the [elementary voltage test](https://github.com/eliottcassidy2000/math/blob/fdeee87001fd769c54dbbef81c384ba9462d188e/05-knowledge/results/hadamard_doubled_triangle_four_level_voltage_20261212.md) and its [integral lift](https://github.com/eliottcassidy2000/math/blob/d09f45ba3458b9d5d99abf32536aa5e73eda100d/05-knowledge/results/hadamard_doubled_triangle_all_prime_critical_positive_rank_20261212.md) to any connected regular abelian p-cover of the doubled triangle, p>=5. Higher ramification multiplies the number of reading packets but never changes their first nonzero read. For a cyclic tower there is an exact critical group, not merely an order.

## Any abelian p-group: valuation from a flag of row spaces

Let G = direct sum_i Z/p^(k_i), K=sum k_i. Gauge two voltage slots to zero. Reducing the resulting four-column voltage matrix modulo p gives an independent family of row vectors: connectedness means the columns generate G and hence its reduction. For j=1,...,max k_i, let W_j be the row space spanned by rows with k_i>=j. Write d(v) for the first nonzero cyclotomic order (2,4,6,8 according to the linked test) of a nonzero projective residue direction.

Then for the lifted tree count tau,

```
v_p(tau) = -K + sum_j p^(sum_i min(k_i,j-1)-(j-1)) * sum_[v in P(W_j)] d(v).
```

Indeed a conductor-p^j character is determined by exponents b_i modulo p^j, each divisible by p^max(0,j-k_i). Its modulo-p exponent on the four voltage slots is formed from the rows with k_i>=j and is nonzero for a primitive character. Fixing a nonzero residue exponent vector leaves p^sum_i min(k_i,j-1) refinements. For a projective residue direction allow its p-1 vectors and divide by the Galois packet size p^(j-1)(p-1), giving the coefficient in the formula. The trivial factor in the tree product is 36/(3|G|), which explains the -K.

At a primitive p^j root let pi= zeta_(p^j)-1. The determinant read only uses the first nonzero coefficient with order at most p-1. Those coefficients modulo p are determined by voltage residues modulo p (binomial coefficients of indices below p can be evaluated modulo p directly). Lower coefficients in p times the integers cannot interfere: the constant and linear coefficients vanish identically, so their order is at least 2+p^(j-1)(p-1) when their integer coefficient vanishes modulo p. The residue degree is one, so the norm contributes exactly d(v). This uses the depth-six cap at 7 and depth-four cap at 5. For equal heights k, the formula becomes `-rk + (sum_[v in P(W_1)] d(v)) (p^((r-1)k)-1)/(p^(r-1)-1)`, with the ratio interpreted as k for r=1.

## Integral exponent and exact cyclic group

The two-by-two augmentation-12 block is still invertible in Z_p[G], leaving the augmentation ideal modulo the determinant as the finite group. For v in the augmentation ideal, solve Dx=|G|v by Fourier inversion with trivial component zero. Each coefficient is a sum of field traces of v_chi chi(-g)/D_chi. The numerator has uniformizer order at least one. The inverse different of Q_p(zeta_(p^j)) allows denominators of order up to p^(j-1)(j(p-1)-1), as seen by differentiating Phi_(p^j)(z)=(z^(p^j)-1)/(z^(p^(j-1))-1) at a root. This bound is at least p-2, while d(v)<=p-1. All these traces are integral, so **p^K kills the finite p-primary group**.

For a cyclic deck group Z/p^k there is a single residue direction, with first read d. Its order has valuation k(d-1). Modulo p the determinant has initial order d in k[T]/(T^(p^k)), so the full scalar cokernel has dimension d and the finite part needs d-1 generators. Each factor is killed by p^k; their exponents sum to k(d-1), forcing every one to be maximal. Thus the exact group is **(Z/p^k)^(d-1)**, for arbitrary lifts of the four voltages above the chosen connected residue direction.

This includes the sixth-read family at 7: five equal cyclic factors at every depth. It gives seven equal cyclic factors at 439 on the eighth-read residue direction, even when all four slots vary in the higher digits.

## Direct small checks

The replay below computes the critical factors from the reduced Laplacian, independently of the cyclotomic test.

```js
function smithExponents(p,n,v){
 const mod=(x,m)=>(x%m+m)%m, N=3*n, L=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>i===j?4:0));
 const [a,b,c,d]=v;
 for(const [i,j,s] of [[0,1,0],[0,1,a],[0,2,0],[0,2,b],[1,2,c],[1,2,d]])for(let x=0;x<n;x++){
  let u=i*n+x,w=j*n+mod(x+s,n);L[u][w]--;L[w][u]--;
 }
 let A=L.slice(1).map(r=>r.slice(1)),h=0,ans=[];
 while(A.length){
 const m=p**(4-h);let i=A.findIndex(r=>r.some(x=>mod(x,p)));
 if(i<0){if(h===3)throw Error('precision');A=A.map(r=>r.map(x=>mod(x,m)/p));h++;continue;}
 let j=A[i].findIndex(x=>mod(x,p)),row=A.splice(i,1)[0],a=mod(row[j],m),inv=1;
 while(mod(a*inv,m)!==1)inv++;
 A=A.map(r=>{let f=mod(r[j]*inv,m);return r.flatMap((x,k)=>k===j?[]:[mod(x-f*row[k],m)]);});if(h)ans.push(h);
 }
 return ans;
}
for(const [p,n,v,expected] of [[7,7,[0,0,5,4],[1,1,1,1,1]],[7,49,[0,0,12,4],[2,2,2,2,2]],[5,25,[1,1,0,1],[2,2,2]]]){
 const z=smithExponents(p,n,v);
 if(JSON.stringify(z)!==JSON.stringify(expected))throw Error(JSON.stringify([p,n,z]));
}
```
