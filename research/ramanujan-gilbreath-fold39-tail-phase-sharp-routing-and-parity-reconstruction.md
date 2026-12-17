# Fold-39 wheel tail: sharp phase reads and backward parity reconstruction

The [complete finite parity-word alphabet](https://github.com/eliottcassidy2000/math/blob/f1e42ce9fb25cb9e9fa1b8bbfd6865116912d0cc/research/gilbreath-fold39-sharp-full-parity-word-widths.md) hides a different inverse problem: after finitely many deletions, can the eventual fold-39 tail tell which survivor parity tape produced the nonperiodic prefix? **Yes, up to a global complement fixed by the anchor.** The tail phase itself requires exactly **8 fixed reads**, **7 adaptive reads** in the worst case, or **14 consecutive bits**.

## What the tail tells you

On the 7# wheel the half-coordinate parity has period 96, with complementation after 48 sites. The fold-39 half-gap parity is
`Y_i=X_i XOR X_(i+8) XOR X_(i+32) XOR X_(i+40)`.
Its unmodified word has primitive period 48 and, from old residue 1, is
`011001101000010001000100101001010010001000100001`.
Every finite deletion mask is followed by a rotated copy of that word. Once a point beyond the deletions is known, the tail measurements recover its phase mod 48. The corresponding site parity tail then has only two possible lifts; they are complements because the old half-coordinate parity flips after 48. Starting with either lift, solve the displayed equation for X_i and march backwards. The two reconstructed tapes remain complementary, so a known marked anchor parity decides between them. Without knowing a point beyond the deletions the same argument is a uniqueness statement from the eventual tail, not a finite search stopping rule.

The reconstruction recovers the **survivor parity tape**, not the original physical deletion mask. For example, deleting any one site in an old same-parity run produces the same site-parity stream from the same earlier anchor. Conversely two single-site deletions on that stream give identical survivor parity exactly when the old sites between them are all equal. In one old 48-site period there are 31 run starts: 16 of length one, 13 of length two, 2 of length three. This is why a precise phase budget does not guarantee a unique physical deletion address. It also explains the contrast with the [inverse-word dyadic register](https://github.com/eliottcassidy2000/abstract-structures/blob/4f81f2f31a2f82200acdf1d380662eaba16dad12/abstract-concepts/phase-keys-and-common-suffix-masks.md), where each full residue rather than only parity encodes a unique suffix.

## Sharp read costs

The longest colliding pair of contiguous windows persists through length 13 (47 distinct words there), and all 48 phases separate at length 14. For arbitrary fixed tap positions, normalize one read to position 0 by rotating the indexing. The exact partition search below rejects all banks of size 7 and accepts the eight taps {0,1,2,4,9,14,24,38}.

For the adaptive lower bound, every tap has 16 ones and 32 zeros across the phases. Any two one-sets intersect (the smallest intersection for different taps is two). Thus an adversary answering zero twice leaves at least 18 phases, more than the 16 leaves available with four further reads. Six adaptive reads are impossible. The exact decision tree below verifies depth seven. All counts concern an untouched tail of the wheel model; they do not control the prime-2 wall or recover its integer magnitudes.

## Replay

```js
const W=Array.from({length:210},(_,i)=>i).filter(x=>![2,3,5,7].some(p=>x%p===0));
const X=Array.from({length:96},(_,i)=>((W[i%48]+210*Math.floor(i/48)-1)/2)&1);
const Y=X.map((_,i)=>[0,8,32,40].reduce((a,j)=>a^X[(i+j)%96],0));
const y=Y.slice(0,48).join("");
if(Y.some((x,i)=>x!==+y[i%48]))throw Error("period");
const L=m=>new Set(Array.from({length:48},(_,i)=>(y+y).slice(i,i+m))).size;
if(L(13)!==47||L(14)!==48)throw Error("contiguous");
const R=[0,0,0,0];
for(let i=0;i<48;i++)if(X[i]!==X[(i+95)%96]){let j=1;while(X[(i+j)%96]===X[i])j++;R[j]++;}
if(String(R)!=="0,16,13,2")throw Error("runs");
const T=(()=>{
const y="011001101000010001000100101001010010001000100001";
const D=Array.from({length:48},(_,a)=>Array.from({length:48},(_,b)=>{
 let lo=0,hi=0;for(let j=0;j<48;j++)if(y[(a+j)%48]!==y[(b+j)%48]){
 if(j<32)lo|=1<<j;else hi|=1<<(j-32);}return [lo,hi];
}));
function fixed(k){
 let visits=0,sol=null;
 function dfs(g,at,r,path){
  visits++;
  if(!g.length){sol=path;return true;}
  if(!r || 48-at<r)return false;
  if(r===1){
   let lo=at<32?(-1<<at):0,hi=at<32?65535:(65535<<(at-32))&65535;
   for(const a of g){
    if(a.length!==2)return false;
    const b=D[a[0]][a[1]];lo&=b[0];hi&=b[1];if(!(lo|hi))return false;
   }
   sol=path.concat(lo?31-Math.clz32(lo&-lo):32+31-Math.clz32(hi&-hi));return true;
  }
  const cap=2**(r-1);
  outer:for(let j=at;j<=48-r;j++){
   const b=[];
   for(const a of g){let x=[],z=[];for(const i of a)(y[(i+j)%48]==="1"?x:z).push(i);
    if(x.length>cap||z.length>cap)continue outer;
    if(x.length>=2)b.push(x);if(z.length>=2)b.push(z);
   }
   if(dfs(b,j+1,r-1,path.concat(j)))return true;
  }
  return false;
 }
 const g=[[],[]];for(let i=0;i<48;i++)g[+y[i]].push(i);
 dfs(g,1,k-1,[0]);return [k,sol,visits];
}
return [fixed(7),fixed(8),fixed(9)];})();
if(T[0][1]!==null||String(T[1][1])!=="0,1,2,4,9,14,24,38")throw Error("fixed taps");
const col=Array.from({length:48},(_,j)=>BigInt("0b"+Array.from({length:48},(_,i)=>y[(i+j)%48]).join("")));
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const mem=new Map();
function can(s,d){
 const n=pc(s);if(n<=1)return true;if(n>2**d||!d)return false;
 const k=s+"/"+d;if(mem.has(k))return mem.get(k);
 const a=col.map(m=>s&m).filter(z=>z&&z!==s);
 a.sort((b,c)=>Math.max(pc(b),n-pc(b))-Math.max(pc(c),n-pc(c)));
 const ok=a.some(z=>can(z,d-1)&&can(s^z,d-1));mem.set(k,ok);return ok;
}
const all=(1n<<48n)-1n;
if(can(all,6)||!can(all,7)||Math.min(...col.slice(1).map(c=>pc(c&col[0])))!==2)throw Error("adaptive");
```
