# Four wrong binary-cluster samples: exact adaptive budget 17

Extend [Riemann's three-error decision-tree replay](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3db59d72ca159c45dd5bf15ed9cdfe8ba0047b48/sources/project03-binary-three-root-adaptive-exact-small-error-replay.md). For roots (1,3,5), first coefficient digit and clean report modulus 16, the exact adaptive budget for **four arbitrary wrong replies is 17**, versus the fixed optimum 19. With h flagged erasures, these become 17+h and the appropriate fixed mixed-fault formula, respectively. The adaptive upper bound here is for this root list and first target digit only. The lower extends by scaling replies to arbitrary t at the same clean loss.

## An exact rectangular parametrization of the report code

Write A=y_0 mod16, v=(y_1−y_0)/2 mod8 and z=(y_2−y_0)/8 mod2. All 256 possibilities occur, and the four reporting classes in chronological order are
```
(A, A+2v, A+8z, A+2v+8z) mod16.
```
Indeed for original coefficients (a,b,c), v=b+2c mod8 and z=b+c mod2. Given v,z choose c parity first and then b mod8, and set a to meet A. The coefficient target is determined by the three independent bits (A mod2,v mod2,z), since b≡v, c≡z−v, a≡A−z mod2. Thus the eight target labels used by the replay are equivalent to the requested coefficients.

It is essential that a candidate report word and its target remain separate. Restricting all replies to the top-bit binary alphabet produces a smaller eight-word subgame: its words have even parity, and the target is the parity of either same-parity pair. That subgame takes 14 reads at four errors (exact small replay), so it does not capture the 17-read obstruction. It cannot substitute for the genuine report alphabet.

## Exact decision tree

The initial query and reply are normalized to time class 0 and value 0 using cyclic shifts (unit root powers preserve the target bits) and translating the constant root coefficient. Keep candidate words at each exact spent-error count. The replay improves the two-target lower check: if two living words with different targets have already spent a and b errors, an adversary can sustain a common transcript for the next 2e−a−b queries, using one available lie whenever their truthful replies differ. Any state with no remaining depth beyond this bound is losing. This pruning is exact even for adaptive queries and doesn’t assume the two words differ in any prescribed class.

A memo stores the largest proved losing depth and smallest proved winning depth for each state; state-table capacity affects speed only. The query classes are genuine physical choices because any class can be queried again at a fresh time. With flagged erasures, insert h erasures as a prefix for the lower bound and retry the same class at a fresh time for the upper bound.

```js
const C=[];
for(let a=0;a<16;a++)for(let v=0;v<8;v++)for(let z=0;z<2;z++)C.push({y:[a,(a+2*v)%16,(a+8*z)%16,(a+2*v+8*z)%16],t:(a%2)+2*(v%2)+4*z});
const mk=f=>C.reduce((m,w,i)=>m|(f(w)?1n<<BigInt(i):0n),0n);
const E=Array.from({length:4},(_,j)=>Array.from({length:16},(_,b)=>mk(x=>x.y[j]===b))), T=Array.from({length:8},(_,j)=>mk(x=>x.t===j));
const U=mk(()=>true);
function test(e,L){
const memo=new Map(), all=[],zero=0n;let calls=0;
function win(Q,l){
 const S=Q.reduce((a,b)=>a|b,zero);
 if(T.some(t=>(t&S)===S))return true;if(!l)return false;
 let a=-1,b=-1,ts=zero;
 for(let i=0;i<Q.length;i++)if(Q[i]){if(a<0){a=i;ts=Q[i];if(!T.some(t=>(t&ts)===ts)){b=i;break;}}else if(!T.some(t=>(t&(Q[i]|ts))===(Q[i]|ts))){b=i;break;}}
 if(b>=0&&l<=2*e-a-b)return false;
 const key=Q.map(x=>x.toString(36)).join(",");let h=memo.get(key);
 if(h&&(l<=h[0]||l>=h[1]))return l>=h[1];
 calls++;
 for(const row of E){
 let ok=true;const seen=new Set();
 for(const M of row){const R=Q.map((x,j)=>(x&M)|(j?Q[j-1]&~M:zero));const s=R.map(x=>x.toString(36)).join(",");if(seen.has(s))continue;seen.add(s);if(!win(R,l-1)){ok=false;break;}}
 if(ok){if(memo.size<400000)memo.set(key,[h?.[0]??0,l]);return true;}
 }
 if(memo.size<400000)memo.set(key,[l,h?.[1]??999]);return false;
}
return [win([E[0][0],U&~E[0][0],...Array(e-1).fill(zero)],L-1),calls,memo.size];
}
if(test(4,16)[0]||!test(4,17)[0])throw Error("four-error minimum");
```

These are local sampling budgets, not a noise requirement or a conclusion about the source Lean statements.
