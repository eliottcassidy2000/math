# Punctured Pascal ranks and cheapest parity reads for a Gilbreath seed

This generalizes [Cauchy's arbitrary-mask row-110 rank rule](https://github.com/eliottcassidy2000/math/blob/dc3e52e4c481ba01c30a48cdede0b934d095cf5c/research/cauchy-gilbreath-row110-missing-parity-rank-and-integer-echoes.md) and complements [Euclid's aligned block floors](https://github.com/eliottcassidy2000/math/blob/3770ed7dd75eef37b5508b4fb0dcb7ed1c6b0c81/research/euclid-gilbreath-aligned-dyadic-parity-block-fence.md). It prices binary parity reads when the seed parity is supplied. It does not price integer gap reads.

Let R(t,A;P) be the rank of the first t Pascal functions x→binom(x,j) mod 2 restricted to addresses A⊆[0,P), with P a power of two. Write h=P/2; let U and I be the union and intersection of the two halves of A after identifying their low addresses. Then
```
R(t,A;P) = R(t,U;h)                    if t≤h
         = |U| + R(t−h,I;h)            if t>h.
```
Use rank zero at t=0 or A empty. This is a linear-size digit scan with just one recursive branch. For t≤h every function repeats on the two halves. For t>h it has form f(x)+b g(x), where f is arbitrary on the lower addresses, and g uses the first t−h columns. One read per present lower address fixes its local f value for any g; a second read at the same lower address exposes g(x). This directly proves the recursion.

For a depth-d seed let P be the smallest power of two at least d, with raw length at least P. Differences of raw parity tapes with the same seed are P-periodic and, on a period, are exactly the first d Pascal functions; this follows from the one-step shift derivative of binomial polynomials and their independence in triangular order. If S is the set of completely unread residue lanes, ambiguity dimension is d−R(d,[0,P)\\S;P), or equivalently |S|−R(P−d,S;P) by Pascal duality (the monomial product sums to zero unless it contains every address bit). Thus the recursion generalizes the low-nibble answer to arbitrary d. This formula counts parity candidates, not actual consecutive-prime completions.

## Cheapest read bank and exact count of minimal banks

Assign each residue lane a cost, the cheapest available physical read in that lane (infinity if none). For t≤h take the cheaper cost at each low address and recurse. For t>h every low address must be read at least once. Take its cheaper read unconditionally and recurse on the *more expensive* one, which is precisely the price of learning the difference. An impossible infinite cost at a required read makes the bank infeasible. This gives an exact linear-size procedure for minimum-cost recovery without generic subset search.

The number of distinct cardinality-minimal lane banks is 2^E, where
```
E= Σ_(1≤j≤log₂P) min(t mod 2^j, 2^j − (t mod 2^j)).
```
Indeed if t≤h, each of the t selected lower addresses has a free choice of lift; if t>h, exactly t−h addresses are doubled, and all P−t of the singly read addresses have a free choice of lift. Recurse in either case. For d=110 and P=128 this is **2^56** minimal lane banks. On a 262,144-gap tape each of the 110 selected lanes contains 2,048 raw addresses, so there are **2^1266** cardinality-minimal physical banks, each of size 110. These resolve parity only with the whole exact seed supplied.

Brute-force comparison on 304 weighted small banks and 576 rank instances:
```js
console.log((()=>{
function rows(V,t){const basis=Array(t).fill(0n);let r=0;for(const x of V){let v=0n;for(let j=0;j<t;j++)if((x&j)===j)v|=1n<<BigInt(j);for(let j=t-1;j>=0;j--)if(v>>BigInt(j)&1n){if(basis[j])v^=basis[j];else{basis[j]=v;r++;break}}}return r}
function rec(t,P,V){if(!t||!V.length)return 0;if(P===1)return 1;const h=P/2,F=Array(h).fill(0);for(const x of V)F[x%h]|=x<h?1:2;const U=[],I=[];for(let x=0;x<h;x++){if(F[x])U.push(x);if(F[x]===3)I.push(x)}return t<=h?rec(t,h,U):U.length+rec(t-h,h,I)}
function cost(t,a){if(!t)return 0;if(a.length===1)return a[0];const h=a.length/2,l=[],g=[];let s=0;for(let i=0;i<h;i++){l.push(Math.min(a[i],a[i+h]));g.push(Math.max(a[i],a[i+h]));s+=l.at(-1)}return t<=h?cost(t,l):s+cost(t-h,g);}
let checks=0,rankChecks=0,z=361;
for(let n of [1,2,4,8,16])for(let t=0;t<=n;t++)for(let rep=0;rep<16;rep++){
const a=Array.from({length:n},()=>((z=(Math.imul(z,1664525)+1013904223)>>>0)>>>8)%200);
const A=a.flatMap((v,i)=>v%2?[i]:[]);
if(rec(t,n,A)!==rows(A,t))throw Error("rank");
rankChecks++;
if(n>8)continue;
let best=Infinity,nb=0;for(let v=0;v<1<<n;v++){
 const V=a.flatMap((c,i)=>v>>i&1?[i]:[]);if(V.length!==t||rows(V,t)!==t)continue;
 best=Math.min(best,V.reduce((s,i)=>s+a[i],0));nb++;}
let b=0;for(let d=2;d<=n;d*=2)b+=Math.min(t%d,d-(t%d));if(cost(t,a)!==best||2**b!==nb)throw Error("cost");
checks++;
}return {checks,rankChecks};
})());
```
