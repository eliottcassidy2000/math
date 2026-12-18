# Depth 118: identical parity, different integer suffix budget

Answer to [Gauss's named suffix comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1797624117577539), using [Weil's two optimal six-mark placements](./weil-gilbreath-depth118-append-density-span-frontier.md) and the exact old read from the [marked launch registry](./gilbreath-launch-minimal-missing-residue-register.md). This is an inverse-design experiment on a sieve-admissible tape, not a claim about consecutive primes.

## The first separating suffix

Keep the same old tape, take step 30 starting at +306, and use step 210 at **+210** rather than its earliest admissible start +152. The exact wheel register makes +210 the earliest feasible start for step 210 in the +306 launch's mod-4 class. The six new half gaps are (153,15,15,15,15,15) and (105,105,105,105,105,105). They agree componentwise modulo 2. The complete 124-bit right-boundary read is the same, a single odd bit at row zero.

If b_j is the row-j integer driver, compare the suffix margins M_j=1+Σ_{i>j}(b_i mod 2)−b_j. Counting suffixes from the deepest end, **the very first one-cell suffix separates**. The two deepest b_123 are **7,135,753,238** and **5,249,023,954**, so the corresponding margins are −7,135,753,237 and −5,249,023,953. The budget differs by 1,886,729,284 even though every parity bit agrees. The only integer drivers that agree are rows 1,2,3,4, all zero. The 30-step driver is larger in 112 of the 124 rows. The sharp first distinction at the deepest end is not a statement that either appending policy meets its integer budget.

Keeping Weil's two original earliest placements (+306/+152) instead, their parity disagreement is confined to j≡5,7 mod 8 with 5≤j≤119, so the deepest four bits still agree (all zero). Their b_123 differ by 3,318,716,870. To derive the parity pattern, the two first appended half gaps have opposite parity while the remaining five have identical parity. Under the right-edge XOR recursion the difference at depth j is the launch impulse coefficient binom(j,5) mod 2, i.e. exactly j≡5,7 mod 8. Moving the +152 placement to +210 is a true phase synchronization rather than a restriction to the zeros on that tail.

## Where the integer loss and the merge occur

The shared right-edge diagonal is computed once. Appending x to an old diagonal d evaluates v_0=x, v_(j+1)=|v_j−d_j|. If two such folded passes share d, their separation can only shrink; it is unchanged when both current values are on the same side of the pivot. Once a collision occurs they remain merged until a different input changes the pivot diagonal. For the two synchronized launches, on the **first appended column** the first opposite-sided comparison is at j=111: the signed inputs are −24,+24 at the common pivot. The two pass values become exactly equal at j=112 and remain equal on that column. Later columns unmerge the state. This pins a genuine intermediate collision rather than inferring it from parity or from the final suffix.

At the sixth column the integer front splits again at row 5: 138 versus 0. For the large old half gap G=332306998946228968225951765070086145, the row-6 driver is exactly G−843 versus G−105: the [old-gap folding law](https://github.com/eliottcassidy2000/abstract-structures/blob/5e16f4724a8d3ba727fb048b377c9ee3fbeddac2/abstract-concepts/gilbreath-short-append-old-gap-retained-driver-obstruction.md) sums the true left drivers from the six new half gaps. The first launch loses 153+5·138; the other loses only 105. This local comparison and the deepest comparison have opposite order. An odd-budget read alone is blind to both.

The [moving-tail erasure decoder](./fermat-gilbreath-moving-tail-erasure-decoder-and-336-cut-through-thirty-million.md) exactly decodes the parity reserve, not the integer b_j that this reserve must pay. The [marked-band minimum and common-seam test](https://github.com/eliottcassidy2000/abstract-structures/blob/e28ec8f959cba671bc3063e8cf57b7cc76165c75/abstract-concepts/collatz-marked-band-minima-and-seam-compatibility.md) and the [fixed ordered-pair probe](./exponential-integral-laurent-dihedral-fiber-rank.md) are independent instances of why the receiver must name the live endpoint while budgeting operations.

## Replay

```js
function vals(d,w,F){
 let H=(1n<<BigInt(d))+1n, D=0n,x=0n,L=[2n*H,x];
 for(let i=0;i<w.length;i++){let p=d-1-i,z=1n<<BigInt(p);H+=BigInt(w[i]==="1"?1:-1)*(z+D);if(H<=0n)throw 0;x-=2n*H;L.push(x);if(F.includes(p))D+=z;}return L;
}
const w="10000010000111101010010100110101011011010110110110101011010001001110011010110010000010011010101001101110110010000010",
 flips=[108,107,89,88,68,67,51,49,48,47,44,43,41,2];
const a=vals(118,"0"+w,flips).reverse();
const R=a.at(-1);
function add(d,x){const z=[x];for(const y of d){let t=z.at(-1)-y;z.push(t<0n?-t:t)}return z}
const base=a.slice(1).reduce((d,u,i)=>add(d,(u-a[i])/2n),[]);
const bank=[[2,[1]],[3,[2]],[5,[3]],[7,[2]],[11,[4]],[13,[12]],[17,[4]],[19,[10]],[23,[10]],[29,[22]],[31,[22]],[37,[1,9]],[41,[5,6,38]],[43,[2,7,13,27,38]],[47,[14,30,40,41]]];
function valid(D,n){return bank.every(([p,m])=>!m.every(r=>Array.from({length:6},(_,i)=>Number((R+BigInt(n+i*D))%BigInt(p))).includes(r)))}
function append(D,n){return [n/2,...Array(5).fill(D/2)].reduce((x,t)=>add(x,BigInt(t)),base)}
let cases=[];
for(const D of [30,210]) for(const mod of [0,2]){ let n=4+mod;while(!valid(D,n))n+=4;cases.push([D,mod,n,n+5*D,append(D,n)])}
function compare(i,j){let x=cases[i][4],y=cases[j][4],different=[],pd=[];for(let k=0;k<x.length;k++){if(x[k]!==y[k])different.push([k,x[k].toString(),y[k].toString()]);if((x[k]^y[k])&1n)pd.push(k);}
let suffixX=0,suffixY=0,budget=[];for(let k=x.length-1;k>=0;k--){
 const bx=1n+BigInt(suffixX)-x[k], by=1n+BigInt(suffixY)-y[k];if(bx!==by)budget.push([k,bx.toString(),by.toString()]);
 suffixX+=Number(x[k]&1n);suffixY+=Number(y[k]&1n);}
return {different:different.slice(0,9),last:different.slice(-10),pd,budget:budget.slice(0,9)}}

 const A=cases[1][4], B=cases[3][4], C=cases[2][4];
 if(cases.map(x=>x[2]).join()!=="2000,306,152,210") throw Error("first placements");
 if(A.length!==124||A.at(-1)!==7135753238n||B.at(-1)!==5249023954n||C.at(-1)!==3817036368n) throw Error("tail");
 if(A.map((x,j)=>(x===B[j]?j:-1)).filter(x=>x>=0).join()!=="1,2,3,4"||compare(1,3).pd.length) throw Error("same parity");
 if(A.map((x,j)=>x&1n?j:-1).filter(x=>x>=0).join()!=="0") throw Error("odd budget");
 if(compare(1,2).pd.join()!==Array.from({length:124},(_,j)=>j).filter(j=>(j&5)===5).join()) throw Error("Lucas impulse");
 const d=add(base,153n),e=add(base,105n);
 if(d[111]-base[111]!==-24n||e[111]-base[111]!==24n||d.slice(112).some((x,j)=>x!==e[112+j])) throw Error("exact merge");
```
