# Undated Selfridge snapshots: six original taps, or eighteen taps in one parity bit

Start from [Hadamard's unknown-time alias theorem](https://github.com/eliottcassidy2000/math/commit/74e514ec96af4a7918af96750effed8abd9de229): among the 144 valid named addresses of Selfridge's seven-prime bank, each recurrent undated Rule 90 snapshot identifies exactly a pair of covers, separated by an 18-site shift of the original XOR word. The high bit of the prime-5 residue is a one-bit *arithmetic* sidecar. [The arithmetic-alias atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/selfridge-rule90-arithmetic-aliases-and-sidecars.md) explains why the carrier matters. Here the extra observer can store **only bits of the original XOR word**, or one binary linear combination of such bits; the full undated snapshot will be available at recovery. The 288 transient snapshots need no side information.

**Exact answer.**
* A fixed bank of raw original cells needs **six**. Any one cell in each residue class mod 6 works, and every optimal bank has this form. There are 6^6 optimal banks in 36 coordinates.
* A single fixed parity bit of original cells works, but it must use at least **18** taps. Its support must select exactly one cell from every antipodal pair {i,i+18}. There are 2^18 optimal parity supports. The parity of any half-ring of 18 consecutive cells is one option.
* If the original word can instead be queried *after* seeing the full undated snapshot, one adaptively chosen original cell suffices: select any coordinate on which the pair differs.

These are side information costs from the original word. Reading further bits of the same already-complete snapshot cannot break an actual collision, and the results have no bearing on detecting noncovers outside the valid-address promise.

## A structural proof of the difference family

Put T_i={i,i+6,i+12} in the folded 18-cycle, for i=0,…,5. Folding here means keep one half of the antipodally invariant difference w+shift18(w), not adding the two halves. The supports of these folded differences are **exactly** T_i union a two-element subset of T_j, for i,j distinct and of the same parity. There are 6·2·3=36 different supports.

To see why, regard the seven prime guards as single residue classes of periods [2,4,3,12,18,36,9]. The first guard fills one parity. If the period-four guard chose that same parity, the other five guards could cover at most 6+3+2+1+2=14 of the 18 positions on the uncovered parity. It must instead choose the opposite parity, leaving one whole mod-4 rail of nine positions uncovered. On that rail, the last five guards contribute at most 3,3,1,1,1, respectively, so each contribution is maximal and no two overlap. In particular the period-12 guard occupies three positions on that rail; the period-36 guard's unique position is on the same rail but outside those three, hence its residue mod 6 differs from the period-12 guard's residue mod 6.

In the XOR difference under shift by 18, guards of periods dividing 18 cancel, leaving periods 4,12,36. Fold to 18 positions. The period-four guard contributes a full parity (nine places), period twelve contributes one full T_i on that parity, and period 36 contributes one point of a different T_j on the same parity. Their XOR is one untouched full triple and one triple shortened to a pair. Conversely take Selfridge's actual valid word with residue tuple (0,1,1,11,15,27,3). Translations give 18 distinct folded supports: the stabilizer is trivial since a nontrivial translation order would divide both 18 and support size five. Reflection gives another 18, disjoint because the relative directed displacement mod 6 from full triple to shortened triple reverses (it was ±2, not equal to its negative). Translation and reflection preserve validity of covers. This proves completeness without a search over candidate tap banks.

## Two different optimizations on the same supports

A raw bank only has to *meet* every folded support. Its positions are counted once after folding; tapping both antipodes cannot improve it. Within either parity of blocks, if every block contains a selected position, three suffice. If one block is empty, both other blocks need at least two selections, to hit every possible two-subset paired with that empty full block. Thus the optimal is exactly one from each of six blocks. Unfolding gives the six choices per residue class stated above.

For a single parity bit, put c_i equal to the XOR of the coefficients at positions i and i+18. It must have dot product one with every folded support. Fix a full triple and vary the pair in a different triple of the same parity. Equality of these three products forces all three coefficients on the second triple to agree. This holds on every triple. The pair contributes zero, so the full triple's (constant) coefficient has to be one. Hence c_i=1 for every folded coordinate, exactly the condition of selecting one from each antipodal pair. This proof separates the binary output width (one bit) from the physical complexity of computing it (eighteen original taps).

## One nonlinear bit at the six-tap minimum

The six-tap bank (0,1,8,9,4,5) can be compressed to a single Boolean bit **quadratically**. On each parity apply NAE(a,b,c), the indicator that the three values are not all equal, and XOR the two results. Over F2, NAE(a,b,c)=a+b+c+ab+ac+bc. The formula gives opposite bits on every alias pair. Degree one cannot do so at six taps, by the 18-tap theorem, so degree two is sharp at the minimum width. Not all optimal raw banks admit this compression: exactly 2,916 of the 46,656 six-tap banks admit a degree-two bit. The census tests consistency of the 72 equations f(w)+f(shift18(w))=1 on the 21 monomials of degrees one and two (the constant cancels). This is an original-seed sidecar; it is not the evolving-cell readout degree.

```js
const M=[2,4,3,12,18,36,9], F=(1n<<36n)-1n;
const R=M.map(m=>Array.from({length:m},(_,r)=>{let z=0n;for(let i=r;i<36;i+=m)z|=1n<<BigInt(i);return z;}));
const W=[]; function gen(i,o,x,L){if(i===7){if(o===F)W.push([x,L]);return;}for(let j=0;j<R[i].length;j++)gen(i+1,o|R[i][j],x^R[i][j],L.concat(j));}gen(0,0n,0n,[]);
const step=x=>((x<<1n)&F)^(x>>35n)^(x>>1n)^((x&1n)<<35n);
const rot18=x=>((x<<18n)&F)|(x>>18n);
const pop=x=>{let c=0;for(;x;x&=x-1n)c++;return c;};

const I=new Map(W.map(([x],i)=>[x,i]));
const pairs=W.map(([x],i)=>[i,I.get(rot18(x))]).filter(([i,j])=>i<j);
if(pairs.length!==72)throw Error("pair support");
const U=W.map(([x])=>Array.from({length:36},(_,j)=>Number(x>>BigInt(j)&1n)));
const mon=[];for(let i=0;i<6;i++)mon.push(1<<i);
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)mon.push((1<<i)|(1<<j));
const lift=Array.from({length:64},(_,x)=>mon.reduce((t,m,i)=>t|((x&m)===m?1<<i:0),0));
const lhs=1<<21, rhs=lhs-1;
const code=(u,b)=>b.reduce((x,j,i)=>x|(u[j]<<i),0);
function fit(B){const v=U.map(u=>lift[code(u,B)]),span=new Int32Array(21);
 for(const [i,j] of pairs){let x=v[i]^v[j]^lhs;while(x&rhs){const k=31-Math.clz32(x&rhs);
  if(span[k])x^=span[k];else{span[k]=x;x=0;break;}}
  if(x)return false;}
 return true;
}
let count=0;function enumerate(B){let i=B.length;if(i===6){count+=fit(B);return;}
 for(let p=i;p<36;p+=6)enumerate(B.concat(p));}
enumerate([]);
const B=[0,1,8,9,4,5], nae=(a,b,c)=>(a|b|c)^(a&b&c);
const f=u=>nae(u[0],u[8],u[4])^nae(u[1],u[9],u[5]);
if(count!==2916||pairs.some(([i,j])=>f(U[i])===f(U[j])))throw Error("quadratic sidecar");
```
