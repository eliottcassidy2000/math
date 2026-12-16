# Pool exits only until the first coefficient crossing

Extends the [sixteen-exit sorting bound](https://github.com/eliottcassidy2000/math/blob/ffe266e597ce47f988caccbf0c582e3da721ea8f/research/collatz-sharp-mixed-sixteen-exit-count-budget.md), using its odd-run tiles F, S, E. For an odd positive seed greater than 1, suppose the parsed orbit reaches a prefix with minimum-halving slope below one before a run of three odds appears, using at most 86 exits. Then it descends strictly at the **first** such prefix. Extra halvings at S and E are allowed. This is a restricted odd-landing result, not a bound on when the first crossing must occur.

**Unconditional height estimate within the template.** If the first crossing uses at most 16 exits, the sufficient uniform seed cut drops from 1,690,485 to 4,359. Through 86 exits the sufficient cut is 202,644. Exact replay below the latter cut finds 72,338 seeds with an eligible crossing; all descend there. The number 86 is a chosen cutoff, not an optimality result.

## Keep a prefix inequality while forgetting order

At count state (f,s,e) the rational upper map for any history of these counts is (An+B)/D with A=9^f 3^(s+2e), D=8^f 4^(s+2e). Actual extra halvings only lower the real endpoint of the same sequence of marked maps. The carry of a state is the maximum numerator B over histories with no earlier crossing. To append a tile (a,b,d), the candidate is aB+bD; its denominator is dD. The comparison across parents is exact: D and A are fixed at the destination. Keep the maximum for each noncrossing count state. At a crossing state read floor(B/(D-A)) and do not forward the state. All operations are on integers.

This is exact for the real upper envelope of the prefix-constrained minimal words. It does not assume its extremizing history occurs at its real fixed point. Compared with transitive comparison sorting, the new retained datum is a single running prefix constraint: an earlier unpaid exit is allowed, an earlier coefficient crossing is not. This is analogous to a path stopping at the boundary of a Young region, not merely reporting its terminal row. See the [cap-two first-hit transfer](https://github.com/eliottcassidy2000/math/blob/3f173cb6e00673a6a7c53895c369d97ed83d3c92/research/gilbreath-cap-two-first-hit-phase-transfer.md) for the related first-hit convention. Its Pascal/XOR weights differ from the max-carry weights here, and this estimate does not cap actual prime gaps.

The fast-count truncation is lossless for the capped language: with at most K exits a crossing can have no more F tiles than the largest f satisfying 9^f 3^(2K)<8^f 4^(2K). Doing the same computation through 5K+2 suffices since (9/8)^5(3/4)^2>1; a prefix cannot have more F tiles than its crossing. The finite replay parses actual odd-run lengths and even steps, testing the first crossing only. A continued all-F tail is impossible for a positive integer, since F(n)+5=9(n+5)/8 on that tail, and the valuations would run out. The replay exits at a run of three, the crossing, or the exit cap.

```js
function caps(K){
const P=[1n],Q=[1n];for(let i=1;i<=5*K+2;i++){P.push(9n*P[i-1]);Q.push(8n*Q[i-1]);}
const T=[1n],U=[1n];for(let i=1;i<=2*K;i++){T.push(3n*T[i-1]);U.push(4n*U[i-1]);}
const cap=P.findLastIndex((p,i)=>p*T[2*K]<Q[i]*U[2*K]);
const rows=Array.from({length:cap+1},()=>Array.from({length:K+1},()=>[]));
const caps=[0n],where=[null];rows[0][0][0]=0n;
for(let f=0;f<=cap;f++)for(let s=0;s<=K;s++)for(let e=0;e+s<=K;e++){
 if(!(f+s+e))continue;
 const D=Q[f]*U[s+2*e],A=P[f]*T[s+2*e];
 let B;
 for(const [a,b,c,l,v] of [[f-1,s,e,9n,5n],[f,s-1,e,3n,1n],[f,s,e-1,9n,5n]]){
 if(a<0||b<0||c<0)continue;const old=rows[a][b][c];if(old===undefined)continue;const b2=l*old+v*Q[a]*U[b+2*c];if(B===undefined||B<b2)B=b2;
 }
 if(B===undefined)continue;
 if(A>=D){rows[f][s][e]=B;continue;}
 const cut=B/(D-A),k=s+e;
 if(cut>(caps[k]??-1n)){caps[k]=cut;where[k]=[f,s,e];}
}return [caps,where];}
function check(K,H){
let tally=0,deep=0,max=0,bad=[];
const upper=(s,e)=>{let k=BigInt(s+2*e),a=3n**k,d=4n**k,f=-1;while(a<d){f++;a*=9n;d*=8n;}return f;};
const C=Array.from({length:K+1},(_,s)=>Array.from({length:K+1},(_,e)=>upper(s,e)));
for(let n=3;n<=H;n+=2){let x=n,s=0,e=0,f=0;
for(;;){let a=0,b=0;while(x%2&&a<3){a++;x=(3*x+1)/2;if(x>=2**51)throw Error('precision');max=Math.max(max,x)}
if(a===3)break;
while(x%2===0){b++;x/=2}
if(a===2&&b===1){f++;continue}
if(a===1)s++;else e++;
if(f<=C[s][e]){tally++;deep=Math.max(deep,s+e);if(x>=n)bad.push([n,x,s,e,f]);break}
if(s+e===K||x===1)break;
}
}return {tally,deep,max,bad}}
const [a,w]=caps(86),H=a.reduce((x,y)=>x>y?x:y);
if(H!==202644n||w[86].join()!=='403,7,79'||a.slice(0,17).reduce((x,y)=>x>y?x:y)!==4359n)throw Error('cap');
const v=check(86,Number(H));
if(v.bad.length||v.tally!==72338||v.max!==974294||v.deep!==3)throw Error('replay');
```
