# Sharp arithmetically admissible widths for adjacent Gilbreath hot windows

[Riemann's actual-prime census](https://github.com/eliottcassidy2000/math/blob/0935cfe4e0ce0834476944f72b2de32603ee1ff3/research/riemann-gilbreath-real-prime-translated-hot-cones.md) supplies small witnesses and finite bounds for caps 10, 12, 14. Here the question is the sharp *all-height admissibility* bound for the higher caps in the [finite cooling table](https://github.com/eliottcassidy2000/math/blob/7a473267db213bff9409c4d35a1eb2da3debcc09/research/heraclitus-gilbreath-bounded-gap-caps-twenty-twentytwo-twentyfour.md).

A word of width w contains w half-gaps. Its apex is obtained by iterating ordinary absolute differences. An adjacent pair is a single width-(w+1) word whose first and last width-w windows both have apex >1. Enforce the indicated number of exceptional gaps on the **union**, not separately on the two windows. Require the union's prime offsets to be admissible, meaning they never cover every residue at a prime.

| Maximum ordinary gap | Exceptions above 8 | Single hot maximum width | Adjacent hot maximum width | Adjacent reversal classes at the maximum | Minimum union span at maximum |
|---:|---:|---:|---:|---:|---:|
| 20 | 2 | 38 | 33 | 13 | 186 |
| 22 | 1 | 37 | 36 | 8 | 214 |
| 24 | 1 | 42 | 40 | 2 | 228 |

These are exact maxima for the admissible model. For actual consecutive odd primes the same upper bounds hold: every potentially wider pair is covered by the cooling table's single-window induction for starts >127, and the replay separately checks starts ≤127. Attainment by primes is **conditional** on Dickson's prime-tuple conjecture; the earlier actual-prime exclusions below 10^15 remain in force.

## Witnesses and the shared versus outside parents

Here are shortest-span words attaining the displayed maxima, expressed in half-gaps:

- Cap 20: (1,2,3,4,3,2,1,2,3,4,2,1,8,9,1,2,3,1,3,2,3,3,3,4,3,3,2,3,4,2,1,2,1,2). Span 186.
- Cap 22: (2,3,1,3,2,3,1,11,1,2,1,2,3,4,3,2,3,4,3,3,3,2,3,4,2,3,3,4,3,2,4,2,4,3,3,3,2). Span 214.
- Cap 24: (1,2,3,4,3,2,1,2,3,3,1,3,2,4,2,3,4,2,1,3,2,4,3,2,3,3,3,4,3,2,1,2,3,4,3,2,1,12,3,2,3). Span 228.

Each of these witnesses has two hot apices (2,2), and their union one row farther up is cold at 0. The three lower apices are (0,2,0); the overlap alone carries the heat. This is forced for **both** cap-24 reversal classes. For the other two caps this is not the only mechanism: in cap 20 the three parents / two hot apices / child profiles, counted in reversal classes in the representative orientations of the replay, are (0,2,0;2,2;0) ×10, (0,3,1;3,2;1) ×1, (2,0,2;2,2;0) ×2. In cap 22 they are (0,2,0;2,2;0) ×3, (3,0,2;3,2;1) ×2, (2,0,2;2,2;0) ×3.

Two adjacent windows cannot both have their **first** threshold hit at the same positive depth, as read down the two left columns from any common lower depth. In fact if the two values at depth d−1 are ≤1, their difference at the left column at depth d is ≤1. Thus persistence under a one-prime shift and preservation of the first hit are different tasks. The right ancestor explains why a smaller left wall does not recover the crossing.

## Explicit arithmetic translation that forces every interloper composite

For a witness let O be the even prime offsets and H its span. List all unmarked even offsets j strictly between 0 and H in increasing order. Assign the successive primes q>H to them, and solve x≡1 (mod 2), x≡−j (mod q) by CRT. This fixes a single residue class x≡r (mod M). Every odd-offset interloper is even; every designated even-offset interloper has its assigned factor, and composite is certain once x exceeds the largest q. At a prime dividing M the marked forms Mt+r+o are nonzero because q>H and o≠j, or because x is odd. At any other prime their admissibility follows bijectively from that of O. The construction has respectively 59, 70, 73 assigned guards. These are explicit admissible progressions with exact interloper certificates. Infinitely many actual realizations on them would follow from the [prime-tuple conjecture as stated by Granville](https://dms.umontreal.ca/~andrew/PDF/Bulletin14.pdf#page=4); this does not establish even one such realization unconditionally at these maxima.

## Keep a late first hit in the left column, and match its value on the right

This is the higher-cap analogue of the [cap-14 depth-21 calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/1c66238f56590ee65bb409eae96b05169dbdbb5b/abstract-concepts/gilbreath-translated-first-hit-21-and-minimal-interloper-wheel.md). Require every proper prefix of the left window to have binary apex, and require the right window's apex to equal the left window's hot apex. The right column may already be hot earlier. The resulting maxima are **depths 31, 31, 37**, with respectively **3, 2, 4 oriented words**. A witness for each is:

- Cap 20: (1,2,1,2,3,4,3,2,3,3,1,3,3,3,5,4,2,1,2,3,4,3,2,4,2,3,4,3,2,1,2,9,1).
- Cap 22: (1,2,3,3,1,3,2,4,2,3,4,2,1,3,2,4,3,2,3,3,3,4,3,2,3,4,3,2,1,2,1,11,1).
- Cap 24: (1,2,3,4,3,2,3,3,4,3,2,4,2,3,4,2,4,2,4,3,2,3,3,3,1,3,3,2,3,4,3,2,1,2,1,12,3,2,3).

For replay, restore each distinct orientation of every `adjacent` representative and apply these two predicates: `z.slice(0,-2).every((_,i)=>apex(z.slice(0,i+1))<=1)` and `apex(z.slice(0,-1))===apex(z.slice(1))`. Scan from the single-hot cutoff down to the first success. The same guards routine forces every interloper composite for these witnesses too. Also, the separate [two-column first-hit obstruction](https://github.com/eliottcassidy2000/math/blob/3a68a8c084cf3261be87833d3f1bb5eafa3ef83f/research/littlewood-gilbreath-translated-first-hot-cone-span-42.md) rules out equal genuine first-hit depths under shift two; neither of those equal-first-depth obstructions prevents the one-sided criterion here.

## Replay

The hot-word recursion is copied in substance from the cooling table. A hot apex must have a hot parent, and admissibility and the cap pass to subwords. Restore both orientations before testing every final half-gap, and sieve the **union** even though its own apex may be cold.

```js

function hotRows(c,k,max){
 const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113];
 function ok(s){for(const p of P){if(p>s.length+1)break;let a=0,nb=1;const seen=new Uint8Array(p);seen[0]=1;for(let i=0;i<s.length;i++){a=(a+s.charCodeAt(i))%p;if(!seen[a]){seen[a]=1;if(++nb===p)return false}}}return true;}
 let cur=[];const out={};
 for(let j=2;j<=c;j++)cur.push({s:String.fromCharCode(j),R:[j],L:[j],e:Number(j>4)});
 for(let w=2;w<=max;w++){
  const next=[],seen=new Set;
  function add(s,L,R,e,j){
   const b=[j];
   for(let i=0;i<R.length;i++)b.push(Math.abs(R[i]-b[i]));
   if(b.at(-1)<=1)return;
   const a=L.concat(b.at(-1)),z=String.fromCharCode(j),v=s+z,t=Array.from(v).reverse().join("");
   const p=v<t?v:t;
   if(seen.has(p))return;
   seen.add(p);if(!ok(p))return;
   next.push({s:p,L:v<t?a:b,R:v<t?b:a,e:e+Number(j>4)});
  }
  for(const {s,L,R,e} of cur){const t=Array.from(s).reverse().join("");for(let j=1;j<=(e===k?4:c);j++){add(s,L,R,e,j);if(t!==s)add(t,R,L,e,j);}}
  cur=next;
  if(cur.length<900&&w>10)out[w]=cur.map(({s})=>Array.from(s,x=>x.charCodeAt(0)));
  if(!cur.length)return {depth:w-1,out};
 }
 return {depth:null,out};
}

function apex(z){z=z.slice();while(z.length>1)z=z.slice(1).map((x,i)=>Math.abs(x-z[i]));return z[0]}
function offsets(z){const O=[0];for(const h of z)O.push(O.at(-1)+2*h);return O}
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1}
function ad(z){const O=offsets(z);for(let p=2;p<=O.length;p++)if(prime(p)&&new Set(O.map(o=>o%p)).size===p)return false;return true}
function adjacent(words,c,k){
 const S=new Set;
 for(const a of words)for(const h of [a,a.slice().reverse()])for(let j=1;j<=c;j++){
  const z=h.concat(j);
  if(z.filter(x=>x>4).length>k||apex(z.slice(1))<=1||!ad(z))continue;
  const a=z.join(","),b=z.slice().reverse().join(",");S.add(a<b?a:b);
 }
 return Array.from(S,s=>s.split(",").map(Number))
}
function guards(z){
 const O=offsets(z),H=O.at(-1);let p=H+1,M=2n,r=1n,n=0;
 for(let j=2;j<H;j+=2)if(!O.includes(j)){
  while(!prime(p))p++;const q=BigInt(p++);
  while((r+BigInt(j))%q)r+=M; M*=q;n++;
 }
 return {r:String(r),M:String(M),n}
}
const P=[];for(let p=3;p<=3000;p+=2)if(prime(p))P.push(p);
for(const [c,k,d,W,N] of [[10,2,38,33,13],[11,1,37,36,8],[12,1,42,40,2]]){
 const h=hotRows(c,k,d+1);
 if(h.depth!==d)throw Error("bad single cutoff");
 for(let w=d;w>=W;w--){
  const S=adjacent(h.out[w],c,k);
  if(S.length!==(w===W?N:0))throw Error("bad pair count");
  if(w===W){
   S.sort((a,b)=>offsets(a).at(-1)-offsets(b).at(-1)||a.join(",").localeCompare(b.join(",")));
   console.log({c,w,n:S.length,witness:S[0],H:offsets(S[0]).at(-1),crt:guards(S[0])});
  }
 }
 for(let i=0;P[i]<=127;i++)for(let w=W+1;w+1<P.length-i;w++){
  const z=P.slice(i+1,i+w+2).map((p,j)=>(p-P[i+j])/2);
  if(Math.max(...z)>c||z.filter(x=>x>4).length>k)break;
  if(apex(z.slice(0,-1))>1&&apex(z.slice(1))>1)throw Error("small prime exception");
 }
}
```

This addresses local translated half-gap cones, not the left edge of the infinite prime triangle.
