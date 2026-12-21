# Exact physical-site read budgets for the full twenty-tape phase

[Weil's adaptive offset decoder](https://github.com/eliottcassidy2000/math/blob/f36b2fb754d1f94b1e2b8c1dfb64f8a0804567ca/research/weil-gilbreath-hexagon-adaptive-prime-offset-reading.md) queries **indexed** prime positions on six named corner tapes. Here the experiment is different: query whether a **physical site at fixed offset** is occupied, and use all twenty candidates from [Gauss's cap-six fourth-parity phase](https://github.com/eliottcassidy2000/math/blob/df613ffc25d47f7320f801fc9351b7a1a14112f8/research/gauss-gilbreath-cap-six-full-phase-torsion-and-prime-scan.md), including the four eleven-gap candidates. Assume the tape is in that finite phase, not that a candidate must occur on primes. Accept at fourth row all ones; if accepted, report z=g3−g6 mod 3. One flagged erased query consumes a read and cannot be reread.

| Target | Fixed, clean | Adaptive, clean | Fixed, one erasure | Adaptive, one erasure |
|---|---:|---:|---:|---:|
| Accept vs reject | 5 | 3 | 8 | 6 |
| Reject, or accept with z | 5 | 5 | 8 | 6 |
| z on the sixteen accepted tapes | 4 | 4 | 8 | 5 |

In each row the only optimal one-erasure fixed bank is {6,10,18,22,36,40,42,46}. These are physical offsets from a known root, not position indices. In contrast an unflagged lie is impossible in every row, even if all sites are read: there are pairs at Hamming distance two with different target answers. For example, 3245435436 has fourth row 111111 and label 1, while 3263435436 has fourth row 111111 and label 0. Their masks differ at just two sites (18 and 22). A received word halfway between them can answer any adaptive read consistently while spending at most one lie on either tape.

## Exact tests

A fixed bank meets each cross-output symmetric difference in at least one site for clean replies, or at least two sites for one flagged erasure. Exhaust all 2^14 banks (endpoints always occupied, and other sites never occupied) to certify the fixed optima. A state of the adaptive minimax records the candidate family, the already queried sites, and whether a flagged erasure remains available. Each split has worst-case depth one plus the maximum of its two answer branches and, if available, its erasure branch (consume the site without reducing the candidates). Asking a site constant on the current family cannot improve the worst case since a truthful reply leaves the same family and erasure budget. The replay exhausts all remaining splits and recomputes each candidate's integer fourth row.

```js
const W=[0,6,10,12,18,22,28,36,40,42,46,52,60,66,76,78],A=[];
for(let m=0;m<1<<14;m++){let t=W.filter((_,j)=>j===0||j===15||((m>>(j-1))&1));let g=t.slice(1).map((v,j)=>(v-t[j])/2);if(g.length<5||g.some(x=>x>6)||g.slice(4).some((x,j)=>((x+g[j])&1)===0))continue;let r=g;for(let k=0;k<4;k++)r=r.slice(1).map((v,j)=>Math.abs(v-r[j]));A.push({m,g:g.join(""),z:(g[2]-g[5]+30)%3,ok:r.every(x=>x===1),r:r.join("")})}
const pc=m=>{let s=0;while(m){m&=m-1;s++}return s};
function costs(A,fn){
 let D=[];for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)if(fn(A[i])!==fn(A[j]))D.push(A[i].m^A[j].m);
 function fixed(h){let b=15,L=[];for(let m=0;m<1<<14;m++){let q=pc(m);if(q>b||D.some(d=>pc(d&m)<h))continue;if(q<b){b=q;L=[]}L.push(m);}
 return [b,L.map(m=>W.slice(1,-1).filter((_,j)=>(m>>j)&1))]}
 let memo=new Map();function go(ids,read,e){if(ids.every(i=>fn(A[i])===fn(A[ids[0]])))return 0;
 let key=(ids.reduce((m,i)=>m|1<<i,0)*2**15)+2*read+e;if(memo.has(key))return memo.get(key);let best=99;for(let j=0;j<14;j++){if(read&(1<<j))continue;let a=ids.filter(i=>!(A[i].m&(1<<j))),b=ids.filter(i=>A[i].m&(1<<j));if(!a.length||!b.length)continue;
 let t=read|1<<j,d=1+Math.max(go(a,t,e),go(b,t,e),(e?go(ids,t,0):0));if(d<best)best=d;}memo.set(key,best);return best}
 let I=A.map((_,i)=>i);return [fixed(1),go(I,0,0),fixed(2),go(I,0,1),Math.min(...D.map(pc))];
}
const out=[costs(A,x=>x.ok),costs(A,x=>x.ok?x.z:-1),costs(A.filter(x=>x.ok),x=>x.z)];

if(A.length!==20||A.filter(x=>x.ok).length!==16||JSON.stringify(out)!=="[[[5,[[6,18,22,36,42],[10,18,22,36,42],[6,10,18,40,42],[6,10,22,40,42],[6,18,22,36,46],[10,18,22,36,46],[6,10,18,40,46],[6,10,22,40,46]]],3,[8,[[6,10,18,22,36,40,42,46]]],6,2],[[5,[[6,18,22,36,46],[10,18,22,36,46],[6,10,18,40,46]]],5,[8,[[6,10,18,22,36,40,42,46]]],6,2],[[4,[[18,22,40,42],[18,22,36,46]]],4,[8,[[6,10,18,22,36,40,42,46]]],5,2]]")throw Error("budget census");
```
