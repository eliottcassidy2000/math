# The exact cap-18 Gilbreath terminal costs at most twice the odd primorial

The [exact reflected terminal lift](https://github.com/eliottcassidy2000/math/blob/69fc54ed04492a03155ebffdc4704b4a9e2099bf/research/gilbreath-exact-00100-cap-eighteen-prime-admissible-lift.md) has six marks, a constant-gap run of L marks, and five more marks. At positive allowed depths n=0 mod 8, L=n-5 (thus L=3 mod 8). The [primorial-or-double result for the core without its closing strip](https://github.com/eliottcassidy2000/abstract-structures/blob/53637cc874baf04a0e7f860528a589158740d71f/abstract-concepts/gilbreath-cap-eighteen-wheel-primorial-or-double.md) remains true with the closing strip present: for all allowed L>=11 the least *positive locally admissible* translation is P or 2P, where P is the odd primorial through L. At L=3 the least translation is 12=4P. This prices local admissibility, not actual consecutive-prime realization.

Index the offsets by j starting at zero. The unscaled doubled offsets C_j are
```
[0,0,4,18,34,34] + [70 repeated L times] + [102,130,150,174,190].
```
The marks for translation A are x+2jA+C_j. For an odd p<=L, if A is a unit the middle run covers all p residues, so necessarily P divides A. If p divides A then the constant ten-offset list is admissible (check p=3,5,7; p>=11 exceeds the number of distinct offsets). The prime 2 never obstructs. No prime >L+11 can obstruct simply by counting marks.

## Compare the same ten-offset packet on both ends

For p in (L,L+11] and A a unit, write s=p-L and beta=A^{-1} mod p. Subtract the first middle mark and divide by 2A. The middle then occupies 0,...,L-1. The missing residues are -1,...,-s. The six head lines in beta have intercepts -6,...,-1 and slopes [-35,-35,-33,-26,-18,-18]. The five closing lines have intercepts -s,...,4-s and slopes [16,30,40,52,60]. Thus an obstruction requires meeting **every** missing residue with this one beta.

Compare over Q first. For each s start with the rational beta values supplied by the line equations at -1, then intersect with the candidate values from each subsequent missing residue, discarding beta=0. The result at s=2 is {-4/35,-1/26,-1/20}; at s=3,...,11 it is empty. The s=1 column is irrelevant for L=3 mod 8, since L+1 is even. For p>664 the rational intersections are exactly the intersections mod p: all denominators are prime to p and all cross-differences between a candidate at -1 and one at a later residue have absolute numerator <=664 *before reduction*. A nonzero cross-difference therefore cannot vanish mod p.

So for all large allowed L only p=L+2 can obstruct. If it is prime, the forbidden **translation** classes are A=-35/4,-26,-20 mod p. None of these doubles to another forbidden class for p>664, as seen by clearing the fixed denominator. Therefore 2P works whenever P fails. Finite checks for L<=664 give only L=3 (factor four), 315 and 659 (factor two). This also isolates exactly when the closing strip matters: its five marks must be coordinated with the same inverse translation as the six head marks, but for a large modulus the joint intersection still occupies just three exceptional residues.

## Short exact replay
```js
const U=[-35,-35,-33,-26,-18,-18],V=[16,30,40,52,60];
const g=(a,b)=>b?g(b,a%b):Math.abs(a);
function key(n,d){let u=g(n,d);if(d<0)u=-u;return (n/u)+"/"+(d/u);}
let bound=0;
for(let s=1;s<=11;s++){
 const B=U.map((c,i)=>[i-6,c]).concat(V.map((c,i)=>[i-s,c]));
 const M=Array.from({length:s},(_,i)=>new Set(B.map(([a,c])=>key(-i-1-a,c)).filter(x=>x!=="0/1")));
 const ans=[...M[0]].filter(x=>M.every(Y=>Y.has(x)));
 if(s===2&&ans.join()!=="-4/35,-1/26,-1/20"||s>=3&&ans.length)throw Error("rational intersection");
 for(const [a,c] of B)for(const [b,d] of B)for(let i=0;i<s;i++)bound=Math.max(bound,Math.abs((-1-a)*d-(-1-i-b)*c));
}
if(bound!==664)throw Error("cross differences");
const prime=p=>{if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;};
let exc=[];
for(let L=3;L<=664;L+=8){
 const C=[0,0,4,18,34,34,...Array(L).fill(70),102,130,150,174,190];
 let P=1n;for(let p=3;p<=L;p++)if(prime(p))P*=BigInt(p);
 const ok=t=>{for(let p=3;p<=L+11;p++)if(prime(p)){
   const A=Number(P*BigInt(t)%BigInt(p));
   if(new Set(C.map((c,j)=>(c+2*j*A)%p)).size===p)return false;
 }return true;};
 let t=1;while(!ok(t))t++;
 if(t>1)exc.push([L,t]);
}
if(JSON.stringify(exc)!=="[[3,4],[315,2],[659,2]]")throw Error("finite exceptions");
```

In particular the logarithm of the least translation still has the odd-primorial scale, and including the exact terminal strip does not add an unbounded cost. A fixed-length consecutive realization still requires a prime-tuples input (as in the linked note), not just this wheel.
