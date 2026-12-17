# Seven line parities identify all twenty chess openings

Read the twenty starts as the twenty legal first moves of standard chess. Encode a move by its two binary squares, source and destination (equivalently, the XOR change of the occupied-square mask). The [39-dimensional chess-line observer](https://github.com/eliottcassidy2000/math/blob/c2661ba60e67a568567e8fee859129e0b140f96a/05-knowledge/results/chess_39_dihedral_knight_integer_20261207/README.md) separates all twenty moves, and their twenty report vectors are even linearly independent over F₂. Ranks and files alone give just six reports: eight pawn single pushes tie, eight doubles tie, and the four knight moves are distinct. In fact **seven individual lines** of the four families are necessary and sufficient to identify an opening. This prices raw lines, not arbitrary pooled linear combinations.

One optimal bank is file b, rank 3, diagonals g1–a7 and h1–a8, and diagonals a1–h8, b1–h7 and g1–h2. Here files and ranks start at zero in the code, and the diagonal indices use x+y and x−y respectively. The replay proves that six lines never suffice, checking all 190 unordered pairs of openings. A line on which the two moves have different parity covers that pair. The search over line subsets uses an exact bit mask of covered pairs, dropping lines constant on all moves and pruning if the union of the remaining lines fails to cover them.

The [39-to-Nim convolution game](https://github.com/eliottcassidy2000/math/blob/c2661ba60e67a568567e8fee859129e0b140f96a/05-knowledge/results/nim39_fraction_dynamics_20261210/CHESS-CLOCK-NIM.md) is a different theorem. It gives literal heaps (2,4,6) for specified idempotent convolution moves on its two binary boards, not for the subsequent legal chess moves. The [chess fortress certificate](https://github.com/eliottcassidy2000/math/blob/c2661ba60e67a568567e8fee859129e0b140f96a/01-canon/theorems/THM-4613-chess-fortress-certificates-as-greatest-fixed-points-and-the-optionality-asymmetry.md) instead uses a closed defended region in the legal chess graph. An opening label is neither certificate. To prove a literal post-opening Nim model requires the relevant game reduction to preserve the allowed continuations, not just the first move or a static binary invariant. To certify mutual fortress would require a legal draw strategy for each side. No such certificate is asserted here.

```js
const M=[];
for(let x=0;x<8;x++)for(const y of [2,3])M.push([8+x,8*y+x]);
for(const [x,S] of [[1,[0,2]],[6,[5,7]]])for(const u of S)M.push([x,16+u]);
function lines(i){
 const x=i%8,y=i>>3;
 return [x,8+y,16+x+y,38+x-y].reduce((b,j)=>b^(1n<<BigInt(j)),0n);
}
const V=M.map(([x,y])=>lines(x)^lines(y));
function rank(A){
 const B=new Map;
 for(let x of A)while(x){const k=x&-x;if(B.has(k))x^=B.get(k);else{B.set(k,x);break;}}
 return B.size;
}
if(rank(V)!==20||new Set(V.map(x=>x&65535n)).size!==6)throw Error("first-layer read");
const J=Array.from({length:46},(_,i)=>i).filter(i=>V.some(x=>x>>BigInt(i)&1n)&&V.some(x=>!(x>>BigInt(i)&1n)));
let D=[];for(let i=0;i<20;i++)for(let j=i+1;j<20;j++)D.push(V[i]^V[j]);
const H=J.map(j=>D.reduceRight((v,d)=>(v<<1n)|((d>>BigInt(j))&1n),0n));
const full=(1n<<190n)-1n,S=Array(H.length+1).fill(0n);
for(let i=H.length-1;i>=0;i--)S[i]=S[i+1]|H[i];
function find(i,k,z,r){
 if(z===full)return r;
 if(!k||i+k>H.length||(z|S[i])!==full)return;
 for(let j=i;j+k<=H.length;j++){
  let v=z|H[j];if(v===z)continue;
  let w=find(j+1,k-1,v,[...r,J[j]]);if(w)return w;
 }
}
if(find(0,6,0n,[])||String(find(0,7,0n,[]))!=="1,10,22,23,38,39,44")throw Error("line bank");
```
