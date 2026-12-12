# A cyclic unit cannot supply the sharp nonlinear jets

[Euler's monomial cutoff](https://github.com/eliottcassidy2000/math/commit/5241cb129c81ed27ac1219745d823b2782cfa482) and [Kaczynski's nonlinear lift](https://github.com/eliottcassidy2000/math/commit/6e027dc5c9d4b7f92909876043be158dae525442) suggest a tempting intermediate model: take all short jets to be powers of one common unit. These are genuinely nonlinear jets, and multiplying them still only adds exponent tags. But **for every even number of short marks and every common dyadic cutoff D≥4, this model cannot attain the sharp boundary basis**. This is a restriction on cyclic unit jets, not on unrestricted nonlinear substitution.

## The Pascal dictionary and its exact rank recursion

Let r be the number of short marks and M=C(r+D−1,D−1) the number of short addresses of total degree at most D−1. The needed boundary basis consists of all products of the jets with those addresses, in F₂[u]/u^M. Suppose the jets are g^(t_i). If g has no linear coefficient, the products cannot span even the coefficient of u. Otherwise substitution v=g−1 is an automorphism of the truncation and reduces to g=1+v. The address a gives (1+v)^(Σ a_i t_i), so the coefficient array is a selected section of Pascal's triangle. Only tags modulo the least power of two P≥M matter.

For any multiset of exponent tags T, let R(m,T) be the rank of the first m coefficient rows. Split T by its lowest bit, then halve after removing that bit, getting T₀ and T₁. Lucas's rule gives

    R(2a,T) = R(a,T₀)+R(a,T₁).
    R(2a+1,T) = R(2a,T)
                + 1{R(a+1,T₀)>R(a,T₀) or R(a+1,T₁)>R(a,T₁)}.

Indeed each row pair at indices 2j and 2j+1 splits by row operations into separate Pascal rows on the two tag buckets. For an extra even row, at least one of its two restrictions must add a dimension. This is a rank counterpart to the [binary equality/XOR phase decoder](https://github.com/eliottcassidy2000/math/commit/6fffbe722db8436f33f663019667a524e9a7a4f2). The rank shortcut is exact even with duplicate exponent tags.

## A forced first-bit imbalance

Turn degree ≤D−1 into degree exactly D−1 by adding one dummy tag zero, which takes the unused degree. Among the r+1 tags let E be even and O odd. The difference between the numbers of even and odd exponent addresses is

    [x^(D−1)] (1−x)^(-E)(1+x)^(-O).

For r even, E+O=r+1 is odd. By taking an absolute value interchange E,O as needed — D−1 is odd — so E>O. The expression becomes the coefficient in (1−x²)^(-O)(1−x)^(-(E−O)), with nonnegative coefficients. It is minimized by E=O+1: moving one odd tag to even multiplies the generating series by (1+x)/(1−x), with nonnegative coefficients and constant 1. Thus its magnitude is at least

    b = C(r/2 + (D−2)/2, (D−2)/2).

The first 2 floor(M/2) rows require floor(M/2) columns of *each* parity to have full row rank. The minority has fewer by at least floor(b/2), so the cyclic-unit model loses at least floor(b/2) dimensions. In particular b≥2 for r≥2 and D≥4. Raising exponents or allowing arbitrary nonlinear choice of the common generator cannot repair the parity deficit.

## Literal ceilings for small cases

The exact maxima for the boundary ranks, in order (r,D)=(2,4),(3,4),(4,4),(2,8), are **9/10, 18/20, 32/35, 33/36**. Thus the first parity obstruction is sharp at two short cutoff-four marks but is not always the only obstruction. The three-short-mark cutoff-four case can balance the first bit yet still fails at deeper digits.

The replay uses the exact rank recursion, sampling comparisons with direct coefficient elimination. It tries every distinct nonzero tag subset modulo P; allowing zero or repetition cannot improve the maxima because that collapses the short addresses to at most r−1 marks and bounds their rank by C(r+D−2,D−1). For comparison the genuine nonlinear boundary ranks 10 and 20 in the first two cases are attained in Kaczynski's lift. The dead end is the common cyclic unit, not nonlinearity itself.

```js
function R(M,T){
 if(!T.length||!M)return 0;
 if(M===1)return 1;
 const U=[],V=[];
 for(const t of T)(t&1?V:U).push(t>>1);
 const a=M>>1,x=R(a,U),y=R(a,V);
 return x+y+Number((M&1)!==0&&(R(a+1,U)>x||R(a+1,V)>y));
}
function addresses(r,n){
 const A=[];
 function go(v,k){
  if(v.length===r){A.push(v);return;}
  for(let i=0;i<=k;i++)go(v.concat(i),k-i);
 }
 go([],n);return A;
}
function direct(T,M){
 const B=new Array(M).fill(0n);let n=0;
 for(const t of T){
  let c=0n;for(let j=0;j<M;j++)if((t&j)===j)c|=1n<<BigInt(j);
  for(let j=0;j<M&&c;j++)if(c>>BigInt(j)&1n){
   if(B[j])c^=B[j];else{B[j]=c;n++;break;}
  }
 }
 return n;
}
function scan(r,D){
 const A=addresses(r,D-1),M=A.length,P=2**Math.ceil(Math.log2(M)),mask=P-1;
 let max=0,best=[],checks=0;
 function go(T,start){
  if(T.length===r){
   const C=A.map(a=>a.reduce((s,v,j)=>s+v*T[j],0)&mask),n=R(M,C);
   if(checks%997===0&&n!==direct(C,M))throw Error('recursion');
   if(n>max){max=n;best=T;}checks++;return;
  }
  for(let j=start;j+(r-T.length)<=P;j++)go(T.concat(j),j+1);
 }
 go([],1);return {r,D,M,P,max,best,checks};
}
const results=[[2,4],[3,4],[4,4],[2,8]].map(([r,d])=>scan(r,d));
if(results.map(r=>r.max).join()!=='9,18,32,33')throw Error('maxima');
console.log(results);
```
