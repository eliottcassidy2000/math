# Rule 90 has an exact dyadic suffix law for Nim entropy

The [one-step loss spectrum](https://github.com/eliottcassidy2000/math/commit/4358240416f1d7e69e704211b0c8157f5c6eebf3) distinguishes full information loss from reversible update. Iterating Rule 90 on *every* lane gives a different temporal phenomenon: at exact dyadic times the whole remaining joint process is a scaled copy of a smaller Nim field. This gives the single-time entropy at every step, and constrains but does not determine the entire innovation list.

Let n≥2 be a power of two, K_n the degree-n binary Nim field, and d≥2 the number of lanes of width n. For a uniform binary tensor X, write Y_j=L((C^j)^(⊗d)X), where L is the multiplication contraction and C=ρ+ρ^(-1) is cyclic Rule 90 with raw rotation ρ. Entropies below are in bits.

## Exact nested suffix law

For every power of two m≥2 dividing n, let j_m=(n−m)/2. In the cyclic ring F₂[z]/z^n, z=ρ+1, the operator C is ρ^(-1)z². Thus im(C^j_m)=im(z^(n−m))=ker(z^m); both sides have dimension m and the first is contained in the second. Since z^m=1+ρ^m, this is exactly the repeated-block subspace of words of raw period dividing m, and C restricted to it is Rule 90 at width m.

The raw embedding repeating the block equals multiplication by a fixed nonzero c_(n,m) in the Nim field, on the subfield K_m. For a doubling of width it is a↦a+αa, where α is the high-half generator in the binary Nim basis and a lies in the lower field; repeat these embeddings. Therefore
```
(Y_(j_m),Y_(j_m+1),...) at width n
    = in law c_(n,m)^d · (Y_0,Y_1,...) at width m,
```
with the embedded K_m and joint law on the right. A uniform tensor maps to the uniform tensor on the repeated-block image, since the linear map onto that tensor product is surjective. This proves the suffix law even for multiple coupled observations on the same uniform input (the updates themselves are the fixed separable Rule 90).

For 0≤j<n/2, put m equal to the least power of two ≥n−2j. Then
`H(Y_j)=m;  for j≥n/2, Y_j=0.`
Indeed pass to the width-m suffix. There the remaining image dimension n−2j is >m/2, by definition of m. The span of products of two vectors from a subspace of dimension >m/2 is all of K_m: otherwise a nonzero trace functional annihilating all products would make that subspace orthogonal to a scaled copy of itself, which is impossible by dimension. Additional lanes can be fixed on nonzero images. Thus Y_j is uniform on the corresponding scaled K_m, not just supported in it.

## Joint bounds and a missing datum

The entire nonzero history has entropy at most (n²+2)/3, the sum of the single-time entropies: each m≥4 occurs m/4 times and m=2 occurs once. It has entropy at least n(n+2)/4. To see this, work at step j on the uniform state in im(C^j)^(⊗d). The kernel of its next update contains tensors with one lane a fixed nonzero vector in im(C^j)∩ker C, other lanes nonzero, and one lane varying freely in im(C^j). Their current products span n−2j bits, all invisible to every later read. Hence the entropy of the current read given all later ones is at least n−2j. Sum in reverse time.

Finite rank tests give total history entropies 6, 21, 78 and 300 for widths 4, 8, 16 and 32. At width 32 the last few reads still have nonzero marginal entropy but add no new bits when the previous history is kept. In contrast the first n/4 reads are independent across the tested widths. The suffix law proves all reverse conditional entropies in a smaller-width suffix embed unchanged, but does not by itself prove the independence conjecture for the initial block. This is a uniform-input quotient result, not a Rule 30 seed claim or a statement about legal game turns.

## Exact replay

The code computes marginal, forward innovation and reverse innovation ranks, including the suffix checks, in two lanes.

```js
console.log((function(){
function prod(a,b,k){
 if(!k)return a&b;
 const s=1n<<BigInt(k-1),h=1n<<s,mask=h-1n;
 const A=a&mask,B=a>>s,C=b&mask,D=b>>s,q=prod(B,D,k-1);
 return (prod(A,C,k-1)^prod(q,h>>1n,k-1))^( (prod(A,D,k-1)^prod(B,C,k-1)^q)<<s);
}
function rank(xs){const p=new Map();let r=0;
 for(let x of xs)while(x){const i=x.toString(2).length;if(p.has(i))x^=p.get(i);else{p.set(i,x);r++;break;}}
 return r;}
function test(k){
 const n=2**k,M=BigInt(n),mask=(1n<<M)-1n,B=Array.from({length:n},(_,i)=>1n<<BigInt(i)),T=n/2;
 const rot=x=>((x<<1n)&mask)^(x>>(M-1n)), inv=x=>(x>>1n)^((x&1n)<<(M-1n)), C=x=>rot(x)^inv(x);
 const v=B.map(x=>{const a=[];for(let t=0;t<T;t++){a.push(x);x=C(x);}return a;});
 const joined=v.flatMap(a=>v.map(b=>a.reduce((x,u,t)=>x^(prod(u,b[t],k)<<BigInt(n*t)),0n)));
 const seq=[0],rev=[0],one=[];
 for(let t=0;t<T;t++){
   const z=rank(joined.map(x=>(x>>BigInt(n*t))&mask));let m=2;while(m<n-2*t)m*=2;
   if(z!==m)throw Error([n,t,z,m]);one.push(z);
 }
 for(let t=1;t<=T;t++){seq.push(rank(joined.map(x=>x&((1n<<BigInt(n*t))-1n))));rev.push(rank(joined.map(x=>x>>BigInt(n*(T-t)))));}
 return {n,one,seq:seq.slice(1).map((x,i)=>x-seq[i]),reverse:rev.slice(1).map((x,i)=>x-rev[i]).reverse()};
}
const out=[2,3,4,5].map(test);
for(let j=1;j<out.length;j++){
 const a=out[j],b=out[j-1];if(JSON.stringify(a.reverse.slice(-b.reverse.length))!==JSON.stringify(b.reverse))throw Error("suffix");
}
return out;
})());
```
