# Sharp wrap counts for a direct all-scale Collatz vote

The [all-scale three/five-cell construction](./collatz-all-scale-three-five-literal-votes-linear-wrap.md) asks one literal bit to give the same orientation (lower order versus upper order) at every scale. This is not the other [raw Petersen class test](./collatz-petersen-raw-parity-three-five-square-locators.md), which forgets orientation and returns the pentagon. On the actual distance-12 progressions r=297,1227 mod 1536, the exact direct-vote wrap caps for G=1,…,18 are:

    1, 11, 21, 31, 37, 41, 47, 51, 61, 67, 71, 73, 81, 83, 89, 97, 101, 103

These are also the exact caps for **five distinct products in a common square giving direct votes** (hence correction of two wrong reports). The upper witnesses can even use five consecutive products. For ten scales the sharp cap is **67**, not the universal packing lower bound 19. These are “at arbitrarily large table orders” results, not exceptions due to small orders and not a lower bound for indirect decoding. There is also a uniform upper bound **96G−95** for one, three or five direct votes on either rail.

## Exact finite model

Write H=1536 and keep the wrap cap W fixed. At sufficiently large minimum table size the quotients on m and m+12 differ by at most one. A direct vote therefore requires a wrap j≤W, with product P=j m+d, 0≤d<12j, for each scale. On the smaller board the quotient is j, and on the other it is j−1. Since the modulus is odd, parity of the reported residue XOR parity of P is quotient parity. Thus all j have the same parity. Distinct orders cannot use the same j because the starting points of their strips are H j apart. Conversely distinct j give distinct large m for fixed P and bounded d.

To realize products P through P+S with the same choices of wraps, replace the bound on d by d+S<12j. For p=P mod H, each option has

    d = p−jr (mod H),   0≤d<12j−S,
    T=(P−p)/H ≡ (jr+d−p)/H (mod j).

At fixed p and parity, take the graph whose vertices are these options, connecting different j exactly when their congruences on T agree modulo gcd(j,k). A clique is equivalent to simultaneous compatibility by generalized CRT. This is exact, not just the common-residue or pair-overlap screen. The rails have the same optimum: replacing every m by −m−12 and the start product P by −P−S−1 maps d to 12j−1−S−d and the residue r to −r−12. Translating the resulting product by H·lcm(j) preserves every congruence and gives arbitrarily large positive orders.

The resulting integer products can always be factored jointly into physical cells in the full shared square, as in the [CRT product lift](./collatz-literal-strip-bank-crt-product-lift.md). After finding P modulo H·lcm(j), assign a different prime factor larger than W+1 to each of P,…,P+S, not dividing the progression modulus. Another CRT constrains the same product parameter. The larger coordinate is then eventually below the smallest order (P/min(m_i) tends to max(j)≤W). This proves existence in the common square, without a square-root aperture claim.

## Ten-scale witness and replay

The ten optimal wraps are `1,11,21,31,37,41,47,51,61,67`, with common initial product residue `42258708575748393 mod 54488127967612416`. On the 297 rail use offsets `0,102,204,306,60,408,162,510,612,366` in this order. Set P to 236380288414468364085852969. The coordinates for products P+i, i=0,…,4, are (p_i,(P+i)/p_i) with p_i=71,73,79,83,89. This supplies five distinct direct votes with shared table orders m=(P−d)/j. Their coordinates fit the common square and all wraps are odd. The reflection/CRT rule gives a witness on the other rail.

The following exact search verifies both lower bounds at S=0 and matching five-product witnesses at S=4 over all residues, through wrap 103. Increasing W cannot decrease optimum, and a five-product witness implies a three-product witness.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a, mod=(a,b)=>(a%b+b)%b;
const target=[1,11,21,31,37,41,47,51,61,67,71,73,81,83,89,97,101,103];
function capacity(W,S,r){
 const D=Array.from({length:W+1},(_,a)=>Array.from({length:W+1},(_,b)=>gcd(a,b)));
 let best=0;
 for(let p=0;p<1536;p++)for(let par=0;par<2;par++){
  const V=[];
  for(let j=par?1:2;j<=W;j+=2)
   for(let d=mod(p-j*r,1536); d+S<12*j;d+=1536)
    V.push([j,mod((j*r+d-p)/1536,j)]);
  function walk(A,k){
   if(k+A.length<=best)return;
   if(!A.length){best=k;return;}
   for(let i=0;i<A.length&&k+A.length-i>best;i++){
    const [j,u]=A[i];
    walk(A.slice(i+1).filter(([l,v])=>j!==l&&(u-v)%D[j][l]===0),k+1);
   }
  }
  walk(V,0);
 }
 return best;
}
for(let g=1;g<=18;g++){
 const W=target[g-1];
 if(capacity(W-1,0,297)!==g-1||capacity(W,4,297)!==g)
  throw Error([g,W]);
}
const J=[1,11,21,31,37,41,47,51,61,67],F=[0,102,204,306,60,408,162,510,612,366];
const Q=[71n,73n,79n,83n,89n],P=236380288414468364085852969n;
const M=J.map((j,i)=>(P-BigInt(F[i]))/BigInt(j));
for(let i=0;i<5;i++)for(let k=0;k<10;k++){
 const p=P+BigInt(i),m=M[k];
 if(p%Q[i]||Q[i]>=m||p/Q[i]>=m||m%1536n!==297n||
    p/m!==BigInt(J[k])||p/(m+12n)!==BigInt(J[k]-1))throw Error([i,k]);
}
```

## A uniform construction with constant 96

Use j=1,97,…,1+96(G−1); they are all odd and coprime to 1536. Use d=7j on the 297 rail and d=5j on the 1227 rail. Here r+d/j is a multiple of 16 on either rail. Therefore j(r+d/j)≡r+d/j modulo 1536 for every chosen j. Choose P divisible by the lcm of the j's and P≡r+d/j mod 1536, a compatible CRT. Then m=P/j−d/j≡r at every scale. Each d leaves at least 5j positions to the nearer end of its strip, enough for P through P+4. Apply the same distinct-factor lift. This improves the constant in the earlier uniform linear construction, but does not assert that the asymptotic best constant is 96.
