# Two wrong reports in the pinned mod-32 Gilbreath audit

Use the pinned depth-eight prime-subsequence audit and its [unique ten-report linear parent](https://github.com/eliottcassidy2000/math/blob/e3363b3eef3b56cce20b44f6f7a67961c971f366/research/gilbreath-mod32-unique-ten-report-mixed-fault-bank.md). These are fixed binary reports of the accessible mod-32 word. The exact endpoint prime remains an input to the decoder, not the encoder. A wrong report is an independent channel error, not a raw-bit error shared among pools.

**Unrestricted binary reports:** two wrong reports require exactly **12**; two wrong plus one flagged erasure require exactly **13**. **Linear reports:** 11 cannot correct two wrong reports. Keeping all ten outputs of the known parent requires **four** extra linear reports to correct two wrong reports, even if the extra reports are allowed to change the parent's kernel. Thus there is a 14-report linear construction. This is an optimum *among parent extensions*, not an assertion that no other 12- or 13-report linear bank exists.

## Nonlinear optimum

The [original pinned audit](https://github.com/eliottcassidy2000/math/blob/f38b62da95acd44db1835e5059c07df7cd133ce4/research/gilbreath-depth-eight-shared-xor-certification-and-one-error.md) contains a 25-clique of mutually conflicting input words. Its images must form a binary distance-five code for two wrong answers. A length-eleven such code extends by overall parity to length twelve and distance six, and the classical bound A(12,6)=24 excludes 25 ([Best et al.](https://neilsloane.com/doc/Me54.pdf), [Brouwer's table](https://aeb.win.tue.nl/codes/binary-1.html)). The same bound excludes twelve outputs at distance six when one flagged erasure is added to the two errors.

For the upper bounds there are at most 28 distinct permitted mod-32 words. The [extended Nordstrom–Robinson code](https://neilsloane.com/doc/forney.pdf) has 256 words of length sixteen and distance six. Fix three coordinates to their most frequent pattern, retain at least 32 words, and delete those three fixed positions. Assign distinct shortened words to the permitted inputs. Puncture one further position for distance five at length twelve. The assignment does not depend on the endpoint. If mod-32 input words coincide they are assigned the same codeword; no conflicting pair has zero packed difference. Explicit shortened code generation and distance checks are below.

## Why an eleven-report **linear** bank is structurally impossible

At distance five, puncturing any coordinate gives the unique ten-report distance-four bank. The full bank must have rank eight: if its rank were nine, each puncture would lower it, so every coordinate unit would be in the full image, impossible. In a three-row parity-check matrix of the rank-eight image all columns must be nonzero (otherwise that puncture lowers the rank). Moreover no two columns can be equal. Indeed puncturing at a syndrome v makes the surviving check matrix the projection of columns into the two-dimensional quotient by v. Any matching column would become zero, but the unique ten-parent check has two nonzero syndromes with five columns each and no zero columns. Eleven distinct nonzero columns cannot fit in three bits. This proof uses the actual parent structure, not a generic linear-code distance table.

## Exact cost of stacking extra pools onto the ten-parent bank

The ten masks are the old nine masks plus their XOR:
```
2353 1648 2064 2099 1808 1281 608 3074 3187 3938
```
Among the 218 conflicting packed differences, exactly 112 have ten-parent weight four. Additional report rows must have no common zero on these 112 vectors; no other differences constrain the new rows at distance five. Work in the full nine-dimensional span, using its archived basis
```
3185 3920 1390 1886 3888 3664 1902 3454 576
```
A three-row supplement leaves a common kernel of dimension at least six. Reduced-echelon enumeration below excludes every six-dimensional subspace avoiding the 112 test vectors. A five-dimensional kernel does exist, with basis in the displayed nine coordinates given by integer masks (1,2,4,240,280). The extra packed observations **321, 579, 1123, 2114** annihilate it and repair all 112 failing differences. In particular this proof did not impose that the extra masks vanish on 3185. The whole fourteen-output distance histogram from weights 5 through 12 is (29,55,52,31,26,20,4,1).

## Deterministic replay

Load the [original audit](https://github.com/eliottcassidy2000/math/blob/f38b62da95acd44db1835e5059c07df7cd133ce4/research/gilbreath-depth-eight-shared-xor-certification-and-one-error.md) code through the definitions of D and parity. Append:
```js
const [U]=D(4), P=[2353,1648,2064,2099,1808,1281,608,3074,3187,3938];
const B=[3185,3920,1390,1886,3888,3664,1902,3454,576];
let enc=[0]; for(let b of B)enc=enc.concat(enc.map(x=>x^b));
const weight=(P,x)=>P.reduce((s,w)=>s+parity(w&x),0);
const low=new Set([...U].filter(x=>weight(P,x)===4));
if(low.size!==112)throw Error("bad low-weight set");
function find(k){
 function go(p,P,S,V){
  if(V.length===k)return V;
  for(let j=p;j<9-(k-V.length)+1;j++){
   const free=((1<<j)-1)^P;
   for(let w=free;;w=(w-1)&free){
    const u=w|1<<j;
    if(!low.has(enc[u])&&S.every(x=>!low.has(enc[x^u]))){
     const ans=go(j+1,P|1<<j,S.concat(S.map(x=>x^u)),V.concat(u));if(ans)return ans;
    }
    if(!w)break;
   }
  }
  return null;
 }
 return go(0,0,[0],[]);
}
if(find(6)||String(find(5))!=="1,2,4,240,280")throw Error("extension rank");
const ext=P.concat(321,579,1123,2114),hist=Array(15).fill(0);
for(let x of U)hist[weight(ext,x)]++;
if(hist.slice(5,13).join()!=="29,55,52,31,26,20,4,1"||hist.slice(0,5).some(Boolean))throw Error("bank");

// Octacode generator [I|M] over Z/4, Gray map; fixed low three binary bits.
const M=[[3,1,2,1],[1,2,3,1],[3,3,3,2],[2,3,1,1]],gray=[0,1,3,2],NR=[];
for(let i=0;i<256;i++){
 const a=Array.from({length:4},(_,j)=>i>>(2*j)&3);
 const b=[...a,...a.map((_,j)=>a.reduce((s,v,k)=>s+v*M[k][j],0)&3)];
 NR.push(b.reduce((s,v,j)=>s|gray[v]<<(2*j),0));
}
const T=NR.filter(x=>!(x&7)).map(x=>x>>3),pop=x=>x.toString(2).replace(/0/g,"").length;
if(T.length!==32||T.some((x,i)=>T.slice(i+1).some(y=>pop(x^y)<6||pop((x^y)>>1)<5)))throw Error("shortened code");
```

Archive pulls: [Golay binary shadow](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-ternary-face-code-shortens-perfect-golay.md) suggests shortening a larger mark code; [the exact common-fault Mondrian bank](https://github.com/eliottcassidy2000/math/blob/f2f6241e42cf95b2089f0a4c860a4320c652cd3a/research/mondrian-ferrers-outer-mixed-fault-sharp-and-two-lie-bounds.md) separates nonlinear lower bounds from linear syndrome constraints; [the exact dyadic-height alias](https://github.com/eliottcassidy2000/math/blob/7a92f9aedecf2dc6ed461525c0fd81af1423f613/research/gilbreath-all-precision-quadratic-ramp-sign-tape-alias.md) reminds why protected observations do not enlarge the validity domain of the pinned audit.
