# Transposed Pascal selectors for every Gilbreath deletion coefficient

Let a[0],...,a[N] be the parities of the **normalized points** (for odd primes, a[i]=(p[i]−1)/2 mod 2), not the half-gap parities. Mark a set T of possible deletions, keeping the terminal point. Consider the endpoint height after forming half-gaps and iterating absolute differences to a singleton. Modulo 2 this is the Pascal-binomial functional on the *retained points*. Write the result as a multilinear Boolean polynomial in the named deletion flags. The coefficient for any subset U of T is a linear form on the original normalized points, given without enumerating deletion masks:

```
left(i)  = #{u in U : u < i};  right(i) = #{u in U : u > i}
L_i = i - right(i);            R_i = N-i - left(i)
coefficient(U) = XOR of a[i] over L_i,R_i >= 0 and (L_i AND R_i) = 0.
```

The swap is important: deletions geometrically to the right subtract from the *left* index in the mixed coefficient, and conversely. If i itself is marked, do not count it on either side. This formula costs one scan per named coefficient, not 2^|U| difference triangles. It applies to arbitrary integer point tapes, not just primes, and gives every Boolean coefficient at a fixed absolute endpoint.

## Proof

Work in F2. Absolute subtraction reduces to XOR, so taking half-gaps from normalized points and then taking differences to the bottom is the full Pascal stencil on the retained point row. Define K(L,R)=binom(L+R,L) mod 2 when both arguments are nonnegative, zero otherwise. The contribution of a fixed point still present has kernel K with the remaining counts to its left and right. Use formal variables X,Y and the formal power series
```
sum K(L,R) X^L Y^R = 1/(1+X+Y).
```
Ignoring a potentially deleted selected point for the moment, the coefficient wanted is the [X^i Y^(N-i)] coefficient of (1+X)^l(1+Y)^r/(1+X+Y). In the quotient by 1+X+Y, one can replace (1+X)^l(1+Y)^r by Y^l X^r. The difference divided by 1+X+Y is a polynomial of total degree at most l+r−1; the target has degree N. Since l+r<=N, that polynomial contributes zero. This gives K(i-r,N-i-l), including boundary cases. If i itself is among the deletion flags, terms deleting it have zero contribution from a[i]; taking that Boolean difference leaves precisely the terms keeping it. Finally Lucas's parity rule gives the bit test.

For a reflection-symmetric tape and reflection-invariant U with an even number of points, the selector is symmetric and has no fixed coordinate, hence its selected values cancel in pairs. This is a precise sufficient condition for a parity-invisible mixed coefficient; there is no corresponding automatic cancellation of an integer overflow indicator. See the [four-clean-append integer witness](https://github.com/eliottcassidy2000/math/blob/2ee8bac60bd7ff8acaeacd7b881ec7e54a22450c/research/cauchy-gilbreath-three-omissions-four-clean-intervening-appends.md) and the [four-deletion cube with zero integer top coefficient](https://github.com/eliottcassidy2000/abstract-structures/blob/f778e02e8fc55a20e569fbb713ffd3243752e89d/concepts/marked-path-jet-comparison/gilbreath-pure-fourth-order-omissions-zero-top-coefficient.md). The formula is the exact binary tensor contraction, not an integer-height bound.

## Basis-vector verification

```js
function direct(a,M){let n=a.filter((_,i)=>!M.includes(i));while(n.length>1)n=n.slice(1).map((x,i)=>x^n[i]);return n[0]}
function odd(L,R){return L>=0&&R>=0&&!(L&R)?1:0}
function mixed(a,T){let z=0;for(let i=0;i<a.length;i++){let l=T.filter(x=>x<i).length,r=T.filter(x=>x>i).length;z^=a[i]*odd(i-r,a.length-1-i-l);}return z;}
let trials=0;
for(let n=2;n<=10;n++)for(let s=1;s<1<<(n-1);s++){
 const T=Array.from({length:n},(_,i)=>i).filter(i=>s>>i&1);
 for(let i=0;i<n;i++){let a=Array(n).fill(0);a[i]=1;let z=0;for(let d=s;;d=(d-1)&s){z^=direct(a,T.filter(j=>d>>j&1));if(!d)break;}if(z!==mixed(a,T))throw Error([n,T,i,z]);trials++;}
}

if(trials!==9162)throw Error("coverage");
console.log(trials);
```
