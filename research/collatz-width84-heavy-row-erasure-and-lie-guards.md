# Erasure and lie budgets for the width-84 heavy-row router

This protects the routing decision from [the sharp suffix-bit census](https://github.com/eliottcassidy2000/math/blob/39f7dcde257d08364c852e55aee436742bfd5dba/research/collatz-width84-two-heavy-ternary-rows-sharp-suffix-bits.md). It does not protect the arithmetic veto itself. Labels, when retained, are exact. Positions are numbered from the end starting at 1, and physical positions cannot be reread.

| Rows and exact labels | Fixed bits, one erasure | Adaptive bits, one erasure |
| --- | ---: | ---: |
| 16 final rows, no label | 5 | 4 |
| 16 final rows, branch label | 4 | 3 |
| 2,335 coarse rows, branch label | impossible | impossible |
| 2,335 coarse rows, branch and odd count | 15 | not evaluated here |

The fixed-bank test is exactly distance at least two on every opposite-class pair with matching labels. Across all 16 final rows the nearest such pair differs just at positions 7 and 9, with or without the exact labels. No raw word bank can therefore correct one wrong bit, even by reading all 18 positions or using feedback. Across the coarse bank there is a distance-one conflict if only the branch is retained; retaining the odd count removes every distance-one conflict but leaves distance-two conflicts. Thus at this stage the odd count has another role besides routing: it makes a single erased position recoverable at all.

**Two pooled parity checks suffice for a wrong report on all 2,335 rows, given the branch and the 18 ordinary reads.** Use XORs of positions (12,13,14,16,18) and (4,9,14,16,18). The single wrong bit may be in an ordinary or a pooled report. If the odd count is also known, shorter checks work: (12,13,17) and (9,10,11).

Proof: label each position by the two-bit column describing its membership in the two checks. Any opposite-class pair differing in one position needs column 11; any pair differing in two positions needs different columns. Pairs already at distance at least three need no checking. The displayed read sets meet these requirements. Two additional binary reports are necessary without the odd count because a distance-one pair needs two more differences. With the odd count, the conflict edges 7−9, 9−13 and 7−13 form a triangle and enforce three different two-column labels for these positions. This last lower bound is for linear XOR checks, not arbitrary nonlinear reports. Indeed a nonlinear extra bit that knows the answer would be a different model.

## Exact replay

Run the linked width-84 depth-66 base replay through the definition of `rows`, then the [ternary-digit refinement](https://github.com/eliottcassidy2000/math/blob/a1e2e7f5ff0aafd6846a6a95c3b8261658d6008d/research/collatz-width84-two-depth66-subtrees-two-ternary-exponent-digits.md) to obtain `res`. Append the following. In the adaptive search an erasure consumes the position without eliminating any candidate. Monochromatic states stop immediately. At any unresolved state the recurrence tries every unused position and requires a winning continuation for both true replies and, when still available, an erasure.

```js
const X=res.map(r=>[r[0],parseInt(r[1],2),r[2],r[3][0][0].length-1]);
const Y=rows.map(r=>[r.i,parseInt(r.t[4].slice(-18),2),r.t[2]]);
const HH=X.filter(u=>u[3]===2), pc=n=>{let k=0;for(;n;n&=n-1)k++;return k;};
const mask=S=>S.reduce((a,j)=>a|1<<(j-1),0);
function distances(R,g){
 return [...new Set(HH.flatMap(u=>R.filter(v=>!HH.some(h=>h[0]===v[0]&&h[1]===v[1])&&(!g||u[0]===v[0])&&(g<2||u[2]===v[2])).map(v=>u[1]^v[1])))].sort((a,b)=>pc(a)-pc(b));
}
function fixed(R,g,d){
 const ds=distances(R,g);if(pc(ds[0])<d)return null;
 let best=99;for(let m=1;m<1<<18;m++){const k=pc(m);if(k<best&&ds.every(v=>pc(m&v)>=d))best=k;}
 return best;
}
const f=[fixed(X,0,2),fixed(X,1,2),fixed(Y,1,2),fixed(Y,2,2)];
if(String(f)!=='5,4,,15')throw Error('fixed');
if([0,1,2].some(g=>pc(distances(X,g)[0])!==2))throw Error('closest final rows');
for(const g of [1,2]){
 const [a,b]=(g===1?[[12,13,14,16,18],[4,9,14,16,18]]:[[12,13,17],[9,10,11]]).map(mask);
 const ds=distances(Y,g);
 for(const v of ds)if(pc(v)+pc(a&v)%2+pc(b&v)%2<3)throw Error('lie');
 if(g===2&&![[7,9],[9,13],[7,13]].every(e=>ds.includes(mask(e))))throw Error('triangle');
}
const H=X.reduce((m,r,i)=>m|((r[3]===2?1:0)<<i),0),full=(1<<X.length)-1;
const B=Array.from({length:18},(_,k)=>X.reduce((m,r,i)=>m|((r[1]>>k&1)<<i),0));
const left=X.reduce((m,r,i)=>m|((r[0]===0?1:0)<<i),0), memo=new Map();
function ok(S,M,e,L){
 if(!(S&H)||!(S&~H))return true;if(!L)return false;
 const key=[S,M,e,L].join();if(memo.has(key))return memo.get(key);
 for(let i=0;i<18;i++)if(!(M>>i&1)){
  const z=S&B[i],n=M|1<<i;if(!z||z===S)continue;
  if((!e||ok(S,n,e-1,L-1))&&ok(z,n,e,L-1)&&ok(S^z,n,e,L-1)){memo.set(key,true);return true;}
 }
 memo.set(key,false);return false;
}
if(ok(full,0,1,3)||!ok(full,0,1,4)||[left,full^left].every(s=>ok(s,0,1,2))||![left,full^left].every(s=>ok(s,0,1,3)))throw Error('adaptive');
```
