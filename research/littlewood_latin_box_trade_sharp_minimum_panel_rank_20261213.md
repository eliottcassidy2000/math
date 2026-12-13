# A Latin box trade gives sharp loss on the smallest prime-palette bank

For p≥5, r≥2, the minimum bank on which r scalar reads can have all proper panels safe but not the whole panel is p^(r−1). The [previous sharp precision theorem](https://github.com/eliottcassidy2000/math/commit/eec26bf750fb34aebce1fded0e61757e6a811ca8) reached all ranks d≥r and only bounded the loss at the minimum rank. At this remaining rank the same formula is exact: on a bank of **p^(r−1) addresses**, the worst loss is
```
(r−1)(p−1)−r  ramified digits.
```
In particular, three quintic reads on just 25 addresses can pass every pair test while losing **five** ramified digits. The witness is a Latin support, not a perturbation of a uniform full-dimensional histogram.

## A binary corner inside a Latin hypercube

Construct a Latin operation * on F_p that restricts to XOR on the symbols {0,1}. For the first two rows of a Latin square take the identity list and the list that transposes symbols 0 and 1 and cycles all remaining symbols. These rows use distinct symbols in each column. Complete them one row at a time: after h rows, the columns and unused symbols form a (p−h)-regular bipartite graph, so Hall's theorem provides the next perfect matching. The 2×2 Latin subsquare is an [intercalate in the usual Latin-trade terminology](https://link.springer.com/article/10.1007/s10801-025-01460-0).

Compose * from left to right on r−1 inputs to obtain F(x). For r=2 simply use F(x)=x. Fixing all but one input leaves a composition of bijections on that input, so F is a quasigroup. On {0,1}^(r−1), F is the XOR of the inputs. Make a second function F' by flipping the output 0↔1 exactly on this Boolean box. In any input line, the change is either absent or swaps the two outputs of the corner points with running coordinate 0 and 1. Thus F' is still a quasigroup. The laws (x,F(x)) and (x,F'(x)) for uniform x both have independent proper marginals: if the last output is kept and one input is dropped, recover the omitted input uniquely from the remaining coordinates.

The difference of the two nonnormalized joint histograms is, up to sign, the unit tensor
```
⊗_(i=1)^r (δ_0−δ_1).
```
There are precisely 2^r changed histogram cells, giving total variation distance 2^(r−1)/p^(r−1) between the two Latin laws. The [zero-marginal support bound](https://github.com/eliottcassidy2000/math/commit/397c60af28ed11f1cdf68f1d2bd70ecd6af8505d) also shows that distance is minimal among distinct Latin laws with identical proper marginals. This is a distance *between two Latin laws*, not necessarily distance to a safe affine law.

## Precisely which digit the trade changes

Write π=1−ζ_p and let S be the unnormalized full-frequency numerator for a proper-independent law, at any a∈(F_p^*)^r. By expanding ζ^(a_i y_i)=1+Δ_i and using proper independence, the proper terms sum to (−1)^(r+1)p^(r−1); the remaining term is divisible by π^r. Since (r−1)(p−1)>r, divide by π^r and reduce modulo π to get
```
S/π^r ≡ (−1)^r (∏ a_i) Σ_y count(y) ∏ y_i    (mod π).
```
The signed box changes this mixed product moment by ±1, since only its all-ones corner has a nonzero coordinate product. Consequently at least one of F,F' has a nonzero mixed moment and attains valuation exactly r at **every** full frequency. Dividing by p^(r−1) proves the claimed loss. Equivalently, the difference of the two numerators factors as ±∏(1−ζ^(a_i)), visibly of valuation r. This proof also gives a finite-field test for when a specified Latin law attains the worst precision loss.

## Replay: deterministic completion and exact mixed moment

```js
function latin(p){
 const T=[Array.from({length:p},(_,i)=>i),
   [1,0,...Array.from({length:p-2},(_,i)=>2+((i+1)%(p-2)))]];
 while(T.length<p){
   const owner=new Int32Array(p).fill(-1);
   function visit(col,seen){
     for(let s=0;s<p;s++)if(!seen[s]&&T.every(row=>row[col]!==s)){
       seen[s]=1;
       if(owner[s]<0||visit(owner[s],seen)){owner[s]=col;return true;}
     }
     return false;
   }
   for(let col=0;col<p;col++)if(!visit(col,new Uint8Array(p)))throw Error("Hall");
   const row=new Int32Array(p);
   owner.forEach((col,s)=>row[col]=s);T.push(Array.from(row));
 }
 return T;
}
for(const p of [5,7,11])for(let r=2;r<=5;r++){
 const T=latin(p),N=p**(r-1),A=new Int32Array(N),B=new Int32Array(N);
 let m=0,n=0,changes=0;
 for(let x=0;x<N;x++){
   let t=x,prod=1,box=true,y=-1;
   for(let i=0;i<r-1;i++){
     const a=t%p;t=(t-a)/p;prod=prod*a%p;box&&=a<2;y=y<0?a:T[y][a];
   }
   A[x]=y;B[x]=box?1-y:y;
   changes+=+(A[x]!==B[x]);m=(m+prod*A[x])%p;n=(n+prod*B[x])%p;
 }
 for(let j=0;j<r-1;j++){
   const step=p**j;
   for(let x=0;x<N;x++)if(Math.floor(x/step)%p===0){
     const a=new Set(),b=new Set();
     for(let t=0;t<p;t++){a.add(A[x+t*step]);b.add(B[x+t*step]);}
     if(a.size!==p||b.size!==p)throw Error("not Latin");
   }
 }
 if(changes!==2**(r-1)||!m&&!n||![1,p-1].includes((n-m+p)%p))
   throw Error("trade or mixed digit");
 if(p===5&&r===3)console.log({firstSquare:T,moments:[m,n]});
}
```
