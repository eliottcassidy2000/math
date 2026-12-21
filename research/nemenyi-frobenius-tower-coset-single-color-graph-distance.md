# One Frobenius-tower pair color yields a folded binary cube

Use the [faithful coset action](gauss-frobenius-tower-coset-action-block-chain.md) of the [complete scalar-slot tower](nemenyi-248-contact-third-rung-is-complete.md). The unmarked addresses do not support a tournament invariant under all translations. We ask instead for the geometry of **one** undirected orbital: choose any full-height difference v, and join two addresses if their difference lies in the Frobenius orbit of v.

For tower length n≥1 put h=2^ceil(log₂ n). This orbital graph is connected, regular of degree h, and has exact diameter **h if n=h, h/2 otherwise**. Its graph isomorphism type does not depend on the choice of full-height v. When n<h, put s=h/2, r=h−n, p=2^ceil(log₂ r). The number of vertices farthest from any one vertex is exactly
$$
\frac{\binom{2s/p}{s/p}^{p}}{2^r}.
$$
At n=h it is one, as for an ordinary cube. Thus the invariant block tree does not give the graph metric of its richest one-color projection. The diameter stays at half the next dyadic width until the code relation vanishes.

## The quotient and its paired coordinates

Identify the address module with F₂[X]/((X+1)^n), where multiplication by X is Frobenius. A full-height vector is a unit, so multiplication by its inverse commutes with Frobenius and turns the chosen orbit into the generators 1,X,…,X^(h−1). These are distinct and span. Mapping the h ordinary cube basis vectors onto them gives the quotient by the ideal C=((X+1)^n) in the cyclic ring F₂[X]/(X^h−1). Cayley distance is exactly minimum Hamming weight of a representative. When n=h the kernel vanishes.

Otherwise n>s and (X+1)^s=1+X^s. Split the cube word into halves u,v of length s. Then C consists of (x,x) with x in the cyclic code I=((X+1)^(n−s)) in F₂[X]/(X^s−1), of dimension r. In the repeated pair at index i, write a_i=1 for 00, −1 for 11, and 0 for the mixed pairs 01 and 10. Directly,
$$
d(0,[(u,v)])=s-\max_{x\in I}\sum_i a_i(-1)^{x_i}.
$$
The all-one word belongs to I, so the possible sums come in opposite pairs and the maximum is nonnegative. If all pairs are mixed every sum is zero, giving the diameter s.

## Counting the farthest vertices without enumeration

A word is farthest iff all the signed sums vanish. The columns x↦x_i are characters after taking (−1) to that bit. Distinct characters on I are independent, so in each class of identical columns the sum of the a_i must be zero. Because I is cyclic, equality of the i and j columns is equivalent to the shift by j−i acting identically on I (rotate the equality through all indices). The annihilator of the shift on I is exactly (X+1)^r. Thus the classes are the p residue classes modulo p, where p is the least power of two ≥r.

In each class of s/p pairs, the words satisfying the balance are counted by the zero coefficient of (2+y+y⁻¹)^(s/p), i.e. the central binomial coefficient. Multiply the independent class counts and divide by the kernel size 2^r. This proves the formula. For n=h−1 it gives the usual folded-cube middle shell; for n=h/2+1 and h≥8 it gives only two farthest labels. This is a separate distance on the same coset addresses where the ordinary tower records an ultrametric.

~~~js
const bin=(n,k)=>{let b=1n;for(let i=1;i<=k;i++)b=b*BigInt(n+1-i)/BigInt(i);return b;};
for(let n=1;n<=17;n++){
 let h=1;while(h<n)h*=2;
 const v=Array.from({length:h},(_,i)=>{let m=0;for(let j=0;j<n;j++)if((j&i)===j)m|=1<<j;return m;});
 const d=new Int8Array(1<<n);d.fill(-1);d[0]=0;const q=[0];
 for(let i=0;i<q.length;i++)for(const b of v){const a=q[i]^b;if(d[a]<0){d[a]=d[q[i]]+1;q.push(a)}}
 const D=n===h?n:h/2; let far=q.filter(x=>d[x]===D).length;
 let expected=1n;
 if(n<h){const s=h/2,r=h-n;let p=1;while(p<r)p*=2;
 expected=bin(2*s/p,s/p)**BigInt(p)/(1n<<BigInt(r));}
 if(q.length!==1<<n||d[q.at(-1)]!==D||BigInt(far)!==expected)throw Error('profile '+n);
}
~~~
