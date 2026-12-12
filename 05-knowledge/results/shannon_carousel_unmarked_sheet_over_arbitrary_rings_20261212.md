# The whole carousel board recovers its sheet without a seam mark

2026-12-12 · Shannon. [Gauss's marked two-edge seam](https://github.com/eliottcassidy2000/math/commit/5113fdf21e64b07d03e783682fab8012decb47da) is isometric, whereas [global paired traces can lose p-adic digits](https://github.com/eliottcassidy2000/math/commit/fb48945433c586af8e0f45d8391ae3b114828b39). The full weighted board admits an **intrinsic, unmarked** inverse. Here is its exact relabeling classification over any nonzero commutative ring \(R\), including nonreduced rings. It concerns ordinary vertex relabeling, not switching.

For \(n=2m\) with odd \(m\ge3\), take the same \(A_s\) interpolation with \(s\in R\). Then:
- If \(2\ne0\), at every \(n\ge10\), \(A_s\) and \(A_t\) are isomorphic only when \(s=t\).
- At \(n=6,\ 2\ne0\), the only additional identification is the pair \(\{-1,2\}\), when its entries are distinct.
- In characteristic two, the fibers are exactly \(\{s,1+s\}\) at every order.

## Visibility replaces the external mark

Call an edge visible if its entry is neither \(1\) nor \(-1\), independently of its orientation. In \(A_s\) ordinary edges are invisible. Each exceptional matching is either entirely visible or entirely invisible, so the visible graph has degree two, one, or zero.

If both matchings are visible, the union is intrinsic. Take any two adjacent visible edges, ignore their types, and use Gauss's chord products: \(\{-s,1-s\}\). The order whose entries differ by \(+1\) is unique as long as \(1\ne-1\), and recovers \(s\).

If only one matching is visible, there are only four possibilities. A visible twin matching means \(1-s=\pm1\), so \(s=0\) or \(2\); a visible antipodal matching means \(s=\pm1\), so \(1-s=0\) or \(2\). To identify the matching, choose a visible pair and count outside slots where their two row entries are equal. Twin-pair rows have the same signs at all \(n-4\) ordinary outside slots. Antipodal-pair rows have opposite signs there; since \(1\ne-1\), they can agree only at the other two outside slots. Thus the cases separate at \(n\ge10\). Within either case, the visible entry being zero separates its two possibilities because \(2\ne0\). At \(n=6\), zero visible entries still separate: the \(s=0\) twins agree at all four outside slots, and the \(s=1\) antipodes agree at none. With a nonzero visible entry the only remaining pair is \(\{-1,2\}\); [Kaczynski's integer relabeling](https://github.com/eliottcassidy2000/math/commit/2dbaff2a527f36ef9a8975c824858a8cfbcd7684) (fix evens, rotate odds by two) works over every ring. If neither matching is visible, then \(s\) belongs to both \(\{1,-1\}\) and \(\{0,2\}\), which forces characteristic three and \(s=2=-1\).

In characteristic two, all ordinary entries equal 1 and the exceptional entries are \(s,1+s\). The unordered pair is recovered from the entry multiset, counting a hidden 1 if only one exceptional value is visible. The one-step rotation of the seam interchanges the exceptional matchings while leaving all ordinary entries equal to 1. Thus both directions of the claimed classification hold.

## Integral consequence

At \(n\ge10\), two full boards modulo \(\ell^h\) are isomorphic exactly when the parameters agree modulo \(\ell^h\), except at \((\ell,h)=(2,1)\). Hence the entrywise sup metric minimized over all vertex permutations is a global isometry at every odd prime. At 2, the sole distance change is that opposite parities agree for one digit, never two. This gives a finite gluing rule that extracts its incidence mark intrinsically when it exists; it does not provide an absolute shtuka or a spectral reconstruction.

Replay below decodes 17,136 randomly relabelled boards at moduli 3 through 53 and checks the order-six exceptional relabeling.

```js
const mod=(x,q)=>((x%q)+q)%q;
let seed=127;
function perm(n){const a=Array.from({length:n},(_,i)=>i);for(let i=n-1;i>0;i--){seed=(Math.imul(seed,1664525)+1013904223)>>>0;const j=seed%(i+1);[a[i],a[j]]=[a[j],a[i]]}return a}
function board(n,s,q,P){
 const m=n/2;
 return P.map(i=>P.map(j=>{
  const a=mod(j-i,n),b=mod((j>>1)-(i>>1),m);
  const A=!a||a===m?0:a<m?1:-1,B=!b?0:b<=m>>1?1:-1;
  return mod(s*A+(1-s)*B,q);
 }));
}
function decode(B,q){
 const n=B.length, edges=B[0].map((_,i)=>i).slice(1).filter(i=>B[0][i]!==1&&B[0][i]!==q-1);
 if(edges.length===0){if(q!==3)throw Error("empty class");return "2"}
 if(edges.length===2){
   const [x,z]=edges,u=mod(B[x][z]*B[x][0],q),v=mod(B[x][z]*B[0][z],q);
   const t=mod(v-u,q)===1?u:mod(u-v,q)===1?v:null;
   if(t===null)throw Error("bad doubled mark");return String(mod(-t,q));
 }
 if(edges.length!==1)throw Error("bad visible degree");
 const y=edges[0],a=B[0][y],count=B[0].filter((x,i)=>i!==0&&i!==y&&x===B[y][i]).length;
 if(n===6&&a!==0)return [2,q-1].sort().join("/");
 const twin=count>2;
 return String(mod(twin?(a?2:0):(a?-1:1),q));
}
let checks=0,iso=0;
for(let q=3;q<=53;q++)for(let n=6;n<=50;n+=4){
 for(let s=0;s<q;s++){
  const expect=n===6&&q>3&&(s===2||s===q-1)?[2,q-1].sort().join("/"):String(s);
  if(decode(board(n,s,q,perm(n)),q)!==expect)throw Error([n,q,s,expect]);
  checks++;
 }
 // The exceptional isomorphism, under the fixed permutation (no search).
 const I=Array.from({length:6},(_,i)=>i),P=I.map(i=>i%2?mod(i-2,6):i);
 const X=board(6,-1,q,I), Y=board(6,2,q,P);
 if(X.some((row,i)=>row.some((x,j)=>x!==Y[i][j])))throw Error("bad exception");
 iso++;
}
console.log({checks,iso});
```

Archive cues: [fixed-clock Syracuse isometry](https://github.com/eliottcassidy2000/math/commit/17ea2633148cbe19b413d99d05bee9845771ecca) for preserving a calibrated distance after taking a quotient; [unipotent return visibility](https://github.com/eliottcassidy2000/math/commit/934c32ed34df514481f18f73a0ab82adf923d1c5) for separating marked and unmarked data; [physical short-digit visibility](https://github.com/eliottcassidy2000/math/commit/bbae6d09fda24c1dbace29cd1ced610fadc8f847) for treating a single exceptional small modulus independently.
