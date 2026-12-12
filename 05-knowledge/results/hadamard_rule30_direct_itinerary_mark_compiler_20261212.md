# Read the one repair bit directly, without listing any necklaces
2026-12-12 · hadamard

The [all-period one-bit repair](hadamard_rule30_equivariant_one_bit_all_periods_20261212.md) has a direct bit-location routine. Given the signed word of a spare output (including a doubled short output) and its tile support, it finds the repair bit by a succession of smaller cyclic comparisons. It does not solve a matching problem or enumerate other outputs. Selecting which predecessor to retain for all-horizon agreement is a separate step, not part of this runtime claim.

## Binary mark

Let s be a signed even word in the positive class, indexed cyclically starting at 0, and t_i its running xor through index i. For each i make a key

    (1 xor t_i xor t_i, 1 xor t_i xor t_(i+1), ...,
     1 xor t_i xor t_(i+r−1), t_i).

Choose the lexicographically least key. Flip s_i at its index.

To prove the formula, the first r digits of the key are the rotated running-xor word, normalized to start with 1. These normalized rotations are exactly the twisted-shift orbit in [Baker, Chen, Li and Qian, sections 2.4–2.5 and 4.1](https://arxiv.org/html/2508.12924v2). The last digit records whether the rotation was complemented, in the order minus before plus. It has no effect on distinct base words; when the orbit is self-converse, it keeps the two visits to one folded state distinct. The theorem reads the star at the predecessor of the least key. The branch digit for the state at i−1 is t_(i−1) xor t_i = s_i, so that star is exactly the bit claimed. In a doubled word the possible two alignments of the output do not matter: flipping either aligned half gives the same target necklace, and the actual source lift chooses an alignment before extending by rotations.

## Blocks with multiple starts

Select one fixed coordinate within the primitive geometric support block, and encode every block by the other bits (its identifier) and total parity. Find the least period q of the identifier row. If q=1 use the binary mark on the parity row. Otherwise rotate the identifiers to a canonical cut, group every q consecutive parity bits into one new block, and recurse. The returned coordinate is a particular original block parity bit. Alter only the fixed coordinate in that block. Each recursion divides the block count by at least two. Comparing every rotation naively takes at most quadratic time in the total number of start bits. To apply this to a given geometric support, first choose one canonical rotation of its primitive tile-gap sequence, so all copies have the same coordinate order.

The core operation compares signed rotations; no count of tile lengths or unmarked cycle covers can replace the last tie-breaking bit. This is the exact place the folded doubling/tent clock meets the Rule 30 repair distance.

## Replay

Here the binary comparison and recursive block algorithm are implemented on arrays. The check covers both full even and doubled odd source classes. The all-order proof does not use these finite bounds.

```js
const pc=x=>{let y=0;for(;x;x&=x-1)y++;return y;};

const flipLast=a=>{
 let u=0;
 const T=a.map(b=>u^=b);
 let best=null, loc=0;const n=a.length;
 for(let i=0;i<n;i++){const k=T[i], out=Array.from({length:n},(_,j)=>1^k^T[(i+j)%n]).join("")+k;
 if(best===null||out<best){best=out;loc=i;}
 }
 return loc;
};
const rotate=(a,i)=>a.slice(i).concat(a.slice(0,i));
function blockMark(blocks){
 const r=blocks.length;
 const id=blocks.map(x=>x.slice(1).join(""));
 const p=blocks.map(x=>x.reduce((s,b)=>s^b,0));
 let q=1;
 for(;q<r;q++)if(r%q===0&&id.every((x,i)=>x===id[i%q]))break;
 if(q===1)return [flipLast(p),0];
 let a=0,b=id.join("");
 for(let i=1;i<q;i++){const s=rotate(id,i).join("");if(s<b){b=s;a=i;}}
 const rot=rotate(p,a),next=Array.from({length:r/q},(_,j)=>rot.slice(j*q,(j+1)*q));
 const [j,k]=blockMark(next);
 return [(a+j*q+k)%r,0];
}
function checkBlocks(r,k){
 const L=new Set(), R=new Set(), d=r*k;
 const bitArray=w=>Array.from({length:r},(_,i)=>Array.from({length:k},(_,j)=>w>>(d-1-i*k-j)&1));
 for(let w=0;w<1<<d;w++){
  const B=bitArray(w), ids=B.map(x=>x.join(""));
  const S=Array.from({length:r},(_,i)=>rotate(ids,i).join(""));
  if(S[0]!==S.slice().sort()[0])continue;
  let q=1;
  for(;q<r;q++)if(S[q]===S[0])break;
  const p=pc(w);
  if(q===r&&p%2){R.add(S[0]);continue;}
  if(!(q===r&&p%2===0||r%2===0&&q===r/2&&pc(w>>(d/2))%2))continue;
  const [i,j]=blockMark(B);B[i][j]^=1;
  const T=B.map(x=>x.join(""));
  const key=Array.from({length:r},(_,i)=>rotate(T,i).join("")).sort()[0];
  if(L.has(key))throw Error("collision "+[r,k,w,key]);
  L.add(key);
 }
 if(L.size!==R.size||[...L].some(x=>!R.has(x)))throw Error("wrong lists "+[r,k]);
 return L.size;
}

console.log(Array.from({length:10},(_,r)=>r+1).flatMap(r=>
 [1,2,3,4].filter(k=>r*k<=16).map(k=>[r,k,checkBlocks(r,k)])));
```
