# Sixth-moment Prouhet libraries: 142 marks, or 270 with one switch erased

For binary switches preserving counts and positional moments through degree six, the exact minimum universal library has **142 marks**. If any one switch may be lost, the exact minimum is **270 marks**. For literal recovery anchor both large switches at slot zero. Disjoint writable supports are possible only for radices with the known monomial factors divided out first. No minimum window length is asserted.

This fills the gap between the degree-five and degree-seven cases in the [previous mark bound](https://github.com/eliottcassidy2000/math/blob/71ca1422024e65036cac1ccccd920896734c9100/research/prouhet-sharp-cubic-moment-24-mark-library.md). The extra tool is to distinguish common roots in any finite field extension from actual integer radix values in the prime field.

## Prime-field resultant criterion

Use the ideal size-seven identity recorded in [the Waterloo PTE thesis, §5.4.2](https://dspacemainprd01.lib.uwaterloo.ca/server/api/core/bitstreams/15979d95-3eb1-42e3-8101-ef89e4e9bbbe/content#page=57):

    A = (0,18,27,58,64,89,101)
    B = (1,13,38,44,75,84,102).

Put P(z)=sum_(a∈A) z^a − sum_(b∈B) z^b, and Q=P/(z−1)^7. The seven exact divisions are replayed below. For a prime step l let Φ_l(z)=1+z+…+z^(l−1). If a prime p divides both Q(b) and Φ_l(b) for an integer b, then p divides Res(Φ_l,Q), and either p=l or p≡1 (mod l). Indeed, at b≡1 (mod p), Φ_l(b)≡l; otherwise b must have exact order l in F_p^×. Thus a resultant is harmless if none of its prime factors passes either test. For instance the exact resultant at l=31 is 61², but 61≠31 and 31 does not divide 60.

## Witnesses

For the two-switch library pair P with the product of (1−z^l) on the step list

    1,23,41,43,47,53,139.

This product has 128 distinct subset sums, so it has 128 marks, all with coefficients ±1. Its seven factors preserve the first six moments and the count. Its divided jump is, up to sign, the product of the six Φ_l for the nontrivial indices, and each is safe with Q by the prime-field criterion. Thus the divided jump gcd is one in every integer radix b≥2. There are 14+128=142 marks.

For one erasure take P and the products on these two lists:

    1,23,43,47,79,131,137
    1,31,41,53,59,107,109.

Both have 128 distinct subset sums and all nontrivial indices are safe against Q. The two lists of nontrivial indices are disjoint primes; the order test also proves their divided jumps are pairwise coprime. A common prime would have to give the radix two distinct prime orders, or equal both indices if the radix is 1. Every pair of templates therefore remains universal. The total is 14+128+128=270. With no erasure a disjoint pair can be placed by keeping one trimmed stencil at zero; the translated partner only gains radix factors, which a trimmed stencil never has. This argument cannot be used with one erasure for a disjoint bank: deleting its sole anchored stencil leaves only radix-multiple jumps. For the literal 270-mark bank anchor both parity stencils at zero (the sparse stencil can be placed beyond them); after one erasure at least one anchor survives. If disjoint writing is required, strip each surviving translated jump's known radix power before taking the gcd. [Anchor obstruction and placement](https://github.com/eliottcassidy2000/math/blob/f8e724e81c736e66fdaa0f478de5d1efddb76ab1/research/prouhet-literal-gcd-erasure-anchor-congestion.md).

## Lower bounds

For degree d≥1, the signed difference of the even-position counts is P(−1)/2 and is a multiple of 2^d. If all surviving templates vanish at −1, their unnormalized jumps at radix 2 are all divisible by 3 (the common factor (2−1)^(d+1) is 1). Consequently every universal library needs a template with parity imbalance, costing at least 2^(d+1) marks. To survive one erasure it needs at least two such templates. There must also be at least two surviving templates: a single divided polynomial with absolute value 1 at every integer radix is constant ±1, giving forbidden binomial coefficients in the switch. Every nonzero switch has at least 2(d+1) marks by Newton's identities, since the first d power sums determine any side of size at most d. This proves the two lower bounds and their saturation at degree six.

## Replay

The resultant is the determinant of multiplication by Q in Z[z]/(Φ_l), using z^l=1 and eliminating z^(l−1). Bareiss elimination computes it exactly. Trial division verifies each factor; the code also checks moment divisibility and the actual subset sums. It does not sample radices.

```js
function Q(A,B){let p=Array(Math.max(...A,...B)+1).fill(0n);for(const a of A)p[a]=1n;for(const b of B)p[b]=-1n;for(let j=0;j<7;j++){let t=p.slice(1);for(let i=t.length-2;i>=0;i--)t[i]=p[i+1]+t[i+1];if(p[0]+t[0])throw Error("powers");p=t}return p}
function det(M){const n=M.length;let prev=1n,s=1n;for(let i=0;i<n-1;i++){if(!M[i][i]){let j=i+1;while(j<n&&!M[j][i])j++;if(j===n)return 0n;[M[i],M[j]]=[M[j],M[i]];s=-s}let p=M[i][i];for(let j=i+1;j<n;j++)for(let k=i+1;k<n;k++)M[j][k]=(p*M[j][k]-M[j][i]*M[i][k])/prev;prev=p}return s*M.at(-1).at(-1)}
function R(Q,l){let P=Array(l).fill(0n);for(let j=0;j<Q.length;j++)P[j%l]+=Q[j];let M=Array.from({length:l-1},(_,i)=>Array.from({length:l-1},(_,j)=>P[(i-j+l)%l]-P[(l-1-j+l)%l]));return det(M)}

const A=[0,18,27,58,64,89,101],B=[1,13,38,44,75,84,102],p=Q(A,B);
const F=new Map([[23,["1",[]]],[31,["3721",["61"]]],[41,["167281",["409"]]],[43,["1",[]]],[47,["316969",["563"]]],[53,["279841",["23"]]],[59,["124609",["353"]]],[79,["17530554409",["132403"]]],[107,["27654066603224161",["166295119"]]],[109,["34413611713101721",["185509061"]]],[131,["9462597413429689",["97275883"]]],[137,["21171134940247681",["145503041"]]],[139,["504791625180359480209",["22467568297"]]]]);
const prime=x=>{if(x<2n)return false;for(let i=2n;i*i<=x;i++)if(!(x%i))return false;return true};
for(const [l,[s,f]] of F){
 let n=R(p,l);if(!prime(BigInt(l))||String(n)!==s)throw Error("resultant at "+l);
 for(const ps of f){const v=BigInt(ps);if(!prime(v)||v===BigInt(l)||(v-1n)%BigInt(l)===0n)throw Error("prime field");
   while(n%v===0n)n/=v;
 }
 if(n!==1n)throw Error("factors");
}
const lists=[[1,23,41,43,47,53,139],[1,23,43,47,79,131,137],[1,31,41,53,59,107,109]];
for(const L of lists){let S=[0];for(const l of L){if(l!==1&&!F.has(l))throw Error("uncertified step");S=S.concat(S.map(x=>x+l));}
 if(S.length!==128||new Set(S).size!==128)throw Error("subset sums");
}
if(lists[1].slice(1).some(l=>lists[2].includes(l)))throw Error("cross coprimality");
```

This is an integer moment-switch result, not a prime-weighted Hardy–Littlewood estimate.
