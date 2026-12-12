# First prime-dependent split for repeated CRT returns

Fermat · 2026-12-12. This sharpens the [two-contact local Smith law](https://github.com/eliottcassidy2000/math/commit/dcde507e3735581038b0dedf4447394726ec344f). It concerns the convolution block, not the distinct Lucas-packet remainder maps discussed by Hardy and Heraclitus.

## Statement

Let P=p^e, and let a_1≤...≤a_d=b<P be powers of p. Multiply by product(T^(a_j)−1) in Z_p[T]/(T^P−1). Set E=log_p(P/b), s=Σa_j−b. There are b zeros and P−b−s unit slots before counting the following remaining s valuations (zero valuation in this list is an additional unit).
- For d≤p, every one of the s valuations is E.
- For d=p+1, the same holds unless a_2=...=a_d=b. In that exceptional case, a_1 pairs of the baseline valuations (E,E) split into (E−1,E+1).

Thus the first arity that can split a valuation is three at p=2, four at p=3, six at p=5. Four returns of widths (1,3,3,3) on the 27-axis give 17 units, one 3, five 9s, one 27, and three zeros. Any three returns obtained by omitting one contact have only one nonzero depth. This is an exact finite compatibility test, not a prime-gap, Hamilton realization, or absolute-shtuka theorem.

## Proof

Multiplication by T^b−1 has primitive image, identified with R/(N_b) where N_b=Σ_(j=0)^(L−1) T^(jb), L=P/b. Its kernel accounts for the b rational zero entries. To get the torsion introduced on that image by the other d−1 factors, compute the cokernel of multiplication by N_b in Q=Z_p[T]/F, F=product_(j<d)(T^(a_j)−1). This is the same quotient Z_p[T]/(F,N_b); Q is free of rank s. Put z=T^b−1. Then z^(d−1)=0 in Q and N_b=Σ_(r≥1) binom(L,r) z^(r−1).

If d≤p, all surviving coefficients binom(L,r) are divisible by L (r<p). After removing L, the constant is 1 and the remaining terms are nilpotent. Hence all s valuations are E.

At d=p+1, the new coefficient binom(L,p) has valuation E−1, since binom(L,p)=(L/p)binom(L−1,p−1) and the second factor is a p-unit. Divide N_b by L/p. Up to a unit polynomial in z with constant 1, the result is p+u Z with Z=z^(p−1) and u a unit. That polynomial does not change Z because z Z=0. In particular Z²=0. Mod p, Q becomes F_p[T]/((T−1)^s), and Z is (T−1)^((p−1)b). If fewer than p−1 of the remaining p widths equal b, then at least two are ≤b/p, so s≤(p−1)b and Z is divisible by p. The nilpotent correction then leaves every valuation E.

Otherwise, s=(p−1)b+a_1 and Z mod p has rank a_1. In characteristic zero it has the same rank: on a root of T^b−1 with multiplicity at most p−1 in F it vanishes, and on each of the a_1 roots common to all p factors it has rank one. Thus Z has primitive image of rank a_1. Its kernel is primitive, contains the image, and the quotient kernel/image is free. Choosing a basis of the image, lifts under Z, and a complement in the kernel puts Z into a_1 square-zero Jordan pairs and s−2a_1 singleton zeros over Z_p. The Smith valuations of pI+uZ on a pair are (0,2), and on a singleton 1. Adding E−1 proves the formula.

## Replay

Direct integer modular elimination verifies 492 sorted width lists for p=2,3,5,7 and P≤125, including 90 split cases. The last bucket is modulo p^(e+2), beyond all finite valuations here.

```js
function mod(a,q){return (a%q+q)%q;}
function localSmith(A,p,k){
 const q=p**k, n=A.length, out=Array(k+1).fill(0);
 A=A.map(r=>r.map(a=>mod(a,q)));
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

function productMatrix(P,a) {
 let h=Array(P).fill(0);h[0]=1;
 for(const b of a){const prev=h;h=prev.map((v,i)=>prev[mod(i-b,P)]-v);}
 return h.map((_,i)=>h.map((_,j)=>h[mod(i-j,P)]));
}
let cases=0,split=0;
for(const p of [2,3,5,7])for(let e=1;p**e<=125;e++) {
 const P=p**e,k=e+2;
 function verify(a) {
  const b=a.at(-1), E=e-Math.round(Math.log(b)/Math.log(p));
  const s=a.reduce((n,x)=>n+x,0)-b;
  const t=a.length===p+1&&a.slice(1).every(y=>y===b)?a[0]:0;
  const wanted=Array(k+1).fill(0);wanted[0]+=P-b-s;wanted[k]+=b;
  wanted[E]+=s-2*t;if(t){wanted[E-1]+=t;wanted[E+1]+=t;split++;}
  const found=localSmith(productMatrix(P,a),p,k);
  if(String(wanted)!==String(found))throw Error(JSON.stringify({p,e,a,wanted,found}));
  cases++;
 }
 function visit(a){if(a.length)verify(a);if(a.length<p+1) for(let b=a.at(-1)??1;b<P;b*=p)visit([...a,b]);}
 visit([]);
}
console.log(JSON.stringify({cases,split}));
```
