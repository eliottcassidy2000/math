# One wrong ternary seam reply: twelve adaptive reads, fifteen fixed

On five labels and distinct four-arc signless queries, the exact adaptive worst case for reconstructing the full labeled binary tournament with one adversarial wrong answer mod 3 is **12**. For fixed queries the [exact price is 15](https://github.com/eliottcassidy2000/math/blob/3c8fbede498039e8b29e2aacc208a8eda7861c6e/research/tournament_five_label_ternary_seam_exact_fixed_fault_prices.md), and [clean adaptive reads take eight](https://github.com/eliottcassidy2000/math/blob/ab1ab08b4e09aa81517de3482eeefd44afab7895/research/tournament_mod3_seams_reconstruct_without_exact_upgrade_20261215.md). No trusted parity report is assumed.

Store P and Q for candidates with zero and one disagreements respectively. Upon reply a keep the matching members of P in P', and set Q' to the matching members of Q together with the mismatching members of P. A query wins iff all three replies win with one fewer read; a singleton (or no feasible input) is terminal. The elementary capacity prune for d remaining reads is |P|(1+2d)+|Q|≤3^d. Indeed each zero-disagreement word generates one no-lie path and two distinct first-lie paths at each of d depths if the tree is completed to exactly d. Each one-disagreement word gets exactly its truthful path. No transcript can identify two words, giving the bound even for adaptive trees.

At depth nine the capacity argument already rules out the first query: every seam has largest residue class 384 among 1024 inputs; the response branch has weight 384·17+640=7168>3^8. The exact decision search rejects depths ten and eleven (93,320 and 1,077,133 nonterminal states in this traversal), and finds a depth-twelve tree (12,266). The replay is exhaustive in the distinct-address adaptive model. It does not exclude a simultaneous scheme using other moduli or precision choices.

```js
function test(depth){const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);const S=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){let U=E[i],V=E[j];if(!U.some(x=>V.includes(x)))S.push(E.map(([a,b],k)=>((U.includes(a)&&V.includes(b))||(U.includes(b)&&V.includes(a)))?k:-1).filter(v=>v>=0));}
const A=[];for(let x=0;x<1024;x++){const q=S.map(r=>r.reduce((s,j)=>s+(x>>j&1),0));A.push(q);}

const T=A.map(q=>q.map(x=>x%3));const memo=new Map();let nodes=0;
function F(P,Q,R,d){if(P.length+Q.length<=1)return true;if(d===0||P.length*(1+2*d)+Q.length>3**d)return false;
const key=R+"/"+d+"/"+P.join(",")+"/"+Q.join(",");if(memo.has(key))return memo.get(key);nodes++;
const opts=[];for(let j=0;j<15;j++)if(R>>j&1){const B=Array.from({length:3},()=>[[],[]]);for(let k=0;k<3;k++){for(const x of P)if(T[x][j]===k)B[k][0].push(x);else B[k][1].push(x);for(const x of Q)if(T[x][j]===k)B[k][1].push(x);B[k][1].sort((a,b)=>a-b);}
const w=z=>z[0].length*(2*d-1)+z[1].length;B.sort((a,b)=>w(b)-w(a));if(w(B[0])<=3**(d-1))opts.push([w(B[0]),j,B]);}
opts.sort((a,b)=>a[0]-b[0]);for(const [_,j,B] of opts)if(B.every(z=>F(z[0],z[1],R&~(1<<j),d-1))){memo.set(key,true);return true}
memo.set(key,false);return false;}return [F(A.map((_,i)=>i),[],32767,depth),nodes];}
for(const d of [9,10,11,12]) console.log(d,test(d));
```
