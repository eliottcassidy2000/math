# Exact worst-case saving from a third final-band Pascal exception

For a dyadic upper band [P,2P), P≥8, let D_k be the raw edit distance allowing at most k output exceptions and either common color. In the abstract binary model,
```
max over tapes (D₂−D₃) = 3P/8.
```
Thus a third exception can save at most **384** raw flips at P=1024. The bound is attainable on a synthetic tape; it is not an estimate for an actual prime prefix.

## Reduce to exact three-exception targets

After the [paired-gap reduction](https://github.com/eliottcassidy2000/math/blob/248a9471dc95ced71e66dc4362722ac178fc8f53/research/gilbreath-final-band-two-exceptions-prime-census.md), the allowed target in the lane cube is an XOR of at most k Boolean monomials. The monomial at low address u is the indicator that all bits in u are set. The metric ignores lane zero, the one free choice of common color. The target sets C₂⊂C₃ need not be linear. In any metric, the maximum of dist(x,C₂)−dist(x,C₃) equals max_(v∈C₃) dist(v,C₂): apply the triangle inequality with a nearest point of C₃, and take x=v for equality.

Any candidate v in C₂ has distance zero. If a three-monomial representation contains a monomial of degree at least two, delete it at cost at most P/4. The only other possibilities are three distinct singleton bits, or the constant and two distinct singleton bits. For the latter, say v=1 XOR x_i XOR x_j. It differs from the single monomial x_i x_j only on assignments with both marked bits zero, so the distance is at most P/4−1 in the punctured metric.

## Three named singleton bits attain the sharp gap

Take v=x_i XOR x_j XOR x_k with T={i,j,k}. Its weight off lane zero is P/2. For any mask A, let F(A) be the signed sum of 2v−1 over its upset, omitting lane zero. Then F(∅)=1; if A contains T, F(A)=P/2^|A|; otherwise F(A)=0. For nonempty A missing a bit of T, flipping that bit pairs opposing signs without leaving the upset. The puncture affects only the empty-address sum.

One allowed monomial saves at most P/8, with equality at A=T. For two monomials the saving is F(A)+F(B)−2F(A union B). If both contain T, the saving is the size of the symmetric difference of their upsets, a subset of the upset of T. If one contains T and the other is nonempty but does not contain T, the second contributes zero and the intersection cannot increase savings. If neither contains T, both contribute zero unless one is empty. In all cases involving an empty address the pair saves at most 1, since union is then the other address and the score is 1−F(other). Thus the best two-exception saving on v is exactly P/8, already attained by one monomial. Its two-exception distance is exactly 3P/8 while its three-exception distance is zero.

This maximum is smaller than the [sharp second-exception gain](https://github.com/eliottcassidy2000/math/blob/a961375b23c37f867494e65a8f3a4c69f2729825/research/gilbreath-final-band-sharp-two-outlier-synergy.md). The model distinguishes choosing a sparse output target from changing raw gaps, and the order-three example shows that two-exception behavior does not determine the third marginal gain.

## The previous two-exception winner on actual primes

Using the [exact endpoint triple score](https://github.com/eliottcassidy2000/math/blob/54a172f7a9c5e4bdbf07e29e05f0e6f893cd71c4/research/gilbreath-upper-half-three-exception-exact-edit-frontier.md), the prefix ending at **993,913** has exact at-most costs **463, 437, 409, 407** for budgets zero through three. There are nine optimal triples, lexicographically first depths (1094,1199,1552), verified by direct physical mismatch count after exhaustive scoring. The pair remains unique at budget two. Thus the third exception saves only two flips there, versus 16 at the separately audited endpoint 993,893, which wins their comparison at cost 406. These are endpoint results, not a three-exception census.

## Replay

The first program computes two full Hamming distance transforms on all 32,896 punctured tapes at widths 8 and 16. The second reuses the pinned endpoint score and checks all 178,433,024 triples at 993,913.

```js
function verify(){
 const out=[];
 for(const P of [8,16]){
  const M=1<<(P-1),A=new Uint16Array(M).fill(P),B=A.slice();
  const U=Array.from({length:P},(_,i)=>{let x=0;for(let j=1;j<P;j++)if((j&i)===i)x|=1<<(j-1);return x});
  A[0]=B[0]=0;
  for(let i=0;i<P;i++){A[U[i]]=B[U[i]]=0;
   for(let j=i+1;j<P;j++){A[U[i]^U[j]]=B[U[i]^U[j]]=0;for(let k=j+1;k<P;k++)B[U[i]^U[j]^U[k]]=0;}
  }
  for(let step=1;step<M;step*=2)for(let z=0;z<M;z++)if(!(z&step)){
   for(const T of [A,B]){const i=T[z],j=T[z+step];T[z]=Math.min(i,j+1);T[z+step]=Math.min(j,i+1);}
  }
  let best=0,ties=0;for(let z=0;z<M;z++){const d=A[z]-B[z];if(d>best){best=d;ties=0}if(d===best)ties++}
  if(best!==3*P/8)throw Error([P,best,ties]);
  out.push([P,M,best,ties]);
 }
 return out;
}
console.log(verify())
```

```js

function setup(B){
 const z=new Uint8Array(B+1),p=[];
 for(let i=2;i<=B;i++)if(!z[i]){if(i>2)p.push(i);if(i*i<=B)for(let j=i*i;j<=B;j+=i)z[j]=1;}
 return p;
}
function exact(p,q,M){
 const at=p.indexOf(q), bit=j=>((p[at-j]-p[at-j-1])>>1)&1;
 const v=Uint8Array.from({length:M},(_,j)=>bit(j)^bit(j+M));
 const W=Int32Array.from(v,(x,j)=>j?1-2*x:0);
 let base=0;for(let j=1;j<M;j++)base+=v[j];
 for(let d=1;d<M;d*=2)for(let x=0;x<M;x++)if(!(x&d))W[x]+=W[x|d];
 const best=[base,Infinity,Infinity,Infinity], n=[1,0,0,0], addresses=[[],[],[],[]];
 function rec(order,w,ary){if(w<best[order]){best[order]=w;n[order]=0;addresses[order]=ary;}if(w===best[order])n[order]++;}
 let checks=0;
 for(let a=0;a<M;a++){const A=base+W[a];rec(1,A,[a]);
  for(let b=a+1;b<M;b++){const ab=a|b,B=A+W[b]-2*W[ab];rec(2,B,[a,b]);
   for(let c=b+1;c<M;c++){const w=B+W[c]-2*(W[a|c]+W[b|c])+4*W[ab|c];
    if(w<=best[3])rec(3,w,[a,b,c]);checks++;
   }
  }
 }
 const proof=addresses.map((S,i)=>{
    let w=0;for(let x=1;x<M;x++)w+=S.reduce((u,a)=>u^Number((x&a)===a),v[x]);
    if(w!==best[i])throw Error("direct verification");
    return S.map(x=>x+M);
 });
 return {q,best,n,proof,checks};
}

const got=exact(setup(1000000),993913,1024);
if(JSON.stringify(got)!=='{"q":993913,"best":[463,437,409,407],"n":[1,1,1,9],"proof":[[],[1552],[1094,1552],[1094,1199,1552]],"checks":178433024}')throw Error(JSON.stringify(got));
console.log(got);
```
