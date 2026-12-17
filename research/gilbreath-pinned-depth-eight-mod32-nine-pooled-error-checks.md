# Nine mod-32 pooled reports suffice for one wrong answer

This closes the 9-or-10 entry in [the endpoint-oblivious pinned depth-eight audit](https://github.com/eliottcassidy2000/math/blob/f38b62da95acd44db1835e5059c07df7cd133ce4/research/gilbreath-depth-eight-shared-xor-certification-and-one-error.md). Pin 2 and the first seven wall heights at 1. Supply the exact terminal prime to the decoder. The audit decides whether its height is 1, for all legal prime-valued prefixes; these can skip primes.

Pack bits of the three varying interior sites exactly as in the original audit, in four-bit chunks with the oddness bit discarded. Use the nine masks

    2353 1648 2064 2099 1808 1281 608 3074 3187

on that input, taking one XOR parity per mask. The 218 forbidden differences have the following output weights, in order from 3 through 8:

    42 70 49 33 20 4

So one wrong pooled answer is correctable. This bank has rank eight on the nine-dimensional difference span. It is not obtained by putting a systematic binary error-check layer onto an optimal six-report audit.

**How it was found.** In the nine-dimensional span take kernel ⟨3185⟩. The list

    3185   3920 1390 1886 3888   3664 1902 3454 576

is a basis. Map the second block onto the four single-bit vectors in the first four output positions. Map the third block onto the four vectors of the form e_5+e_j for j=6,...,9. The image has even parity on its last five positions and is unrestricted on its first four. The only low-weight nonzero words are the singletons and pair sums in the first group, and the pair words in the last group. On the quotient side, the single representatives and pair sums in *each* block avoid the forbidden differences even after adding the kernel generator. This yield a rank-eight bank with minimum forbidden image weight three. It is the same graph-coloring viewpoint as an outer contact check, but here the redundant observations act on the accessible input coordinates rather than appending to a prescribed set.

**Lower bound.** The earlier audit gives a 25-clique in the forbidden-difference Cayley graph. Linearity maps those 25 vertices to a binary distance-three code. The classical [table of binary codes](https://neilsloane.com/doc/Me54.pdf) gives A(8,3)=20, so eight reports cannot work. The following replay independently checks the clique as a difference clique, which is all that this linear lower bound needs.

```js


function prime(n){for(let k=2;k*k<=n;k++)if(n%k===0)return false;return n>=2;}
function edge(c,x){let a=[x];for(const y of c)a.push(Math.abs(a.at(-1)-y));return a;}
function next(c){let S=new Set([1]);for(const c0 of [...c].reverse()){let N=new Set;for(const s of S){N.add(c0+s);if(c0>=s)N.add(c0-s);}S=N;}return [...S].filter(x=>x>c[0]&&prime(x));}
let A=[{a:[2],c:[2]}];for(let j=0;j<7;j++)A=A.flatMap(({a,c})=>next(c).map(x=>({a:[...a,x],c:edge(c,x)})));
const bp=(a,bits)=>[5,6,7].reduce((m,j,i)=>m|((a[j]>>1&((1<<bits)-1))<<(bits*i)),0);
const ends=[...new Set(A.flatMap(o=>next(o.c)))].sort((a,b)=>a-b);
function D(bits,eps=ends){
 const V=new Set;let pairs=0;
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)
 if(eps.some(p=>p>A[i].c[0]&&p>A[j].c[0]&&((edge(A[i].c,p).at(-1)===1)!==(edge(A[j].c,p).at(-1)===1)))){
  V.add(bp(A[i].a,bits)^bp(A[j].a,bits));pairs++;
 }return [V,pairs];
}

function parity(x){x^=x>>8;x^=x>>4;return 0x6996>>(x&15)&1;}

const [U]=D(4), C=[2353,1648,2064,2099,1808,1281,608,3074,3187];
const hist=Array(9).fill(0);
for(const x of U)hist[C.reduce((z,w)=>z+parity(w&x),0)]++;
if(A.length!==28||U.size!==218||hist.join()!=="0,0,0,42,70,49,33,20,4")
  throw Error("mask verification");
const Q=[3560,4072,1512,2024,2792,1256,744,3992,2968,3736,4024,2950,2438,2966,3734,2809,761,1273,1529,2041,697,3769,4025,1257,1513];
if(Q.some((x,i)=>Q.slice(i+1).some(y=>!U.has(x^y))))throw Error("clique lower bound");
```
