# One wrong report: the ternary checksum replaces rereads without increasing the adaptive budget

On the [54-state linked-47-wheel table at row 110](https://github.com/eliottcassidy2000/math/blob/f8f3c1066bbe2337204cf8c2d4a10cd76f02eba9/research/nemenyi-gilbreath-row110-exact-wheel-query-frontier.md), allow each of the 11 active raw sites to be read at most once. Also allow one read of the [published ternary checksum](https://github.com/eliottcassidy2000/math/blob/287213c2bf37cb3b64b585a10338fc2966f3ede3/research/weil-gilbreath-wheel47-one-wrong-report-trit-and-reread-frontier.md). One reply, including the checksum, can be wrong without announcement.

| Task | Exact adaptive attempts |
|---|---:|
| Identify the integer row on every legal state | 10 |
| Decide whether any legal state has the actual row | 9 |
| Certify the actual tape's row, with no obligation on other good tapes | 7 |

The first matches the [10-attempt raw reread strategy](https://github.com/eliottcassidy2000/math/blob/c1114996c2ac70cde8544b222297e89d2687aa40/research/weil-gilbreath-wheel47-one-wrong-report-adaptive-rereads.md) without rereads, versus 12 reports if the raw-plus-trit bank is fixed. The second task must accept every state with the actual integer row; the third must accept the true tape and reject every bad row, but may answer either way on other good tapes. The actual masks are (1,4,3,1), label BBB. For comparison, the specific parity checksum that sums sites 0,3,6,9 mod 2 needs nine adaptive attempts for the third task and cannot solve either of the first two, even using all raw sites.

Exact recurrence: retain two 54-bit masks U,V for tapes consistent with zero and one wrong answers. If observation q produces reply with truth mask B, the new state is (U intersect B, (V intersect B) union (U minus B)). Delete q from the available bank. Stop precisely when all surviving required states share the same label. A reply outside the observation alphabet makes every current zero-error candidate spend its one error and removes all prior one-error candidates; it is no harder than a recognized reply, because no surviving candidate gains an extra lie. At each state try every available query and require success on every reply. Searching budgets below the optimum gives the lower bound; the successful budget gives a decision tree by selecting any successful query. For the relaxed task start with only the actual tape and the wrong-row states. This is the exact finite table, not a claim that a checksum can be inferred from corrupted raw reports.

```js
const w=[0,1,2,0,1,2,0,1,2,0,1],S=[],Y=[];
for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++)for(let l=0;l<2;l++){S.push([4,2,1][i]+8*[4,2,1][j]+64*[6,5,3][k]+512*[2,1][l]);Y.push(["ABC","BBB","BBD"][i][j]+"ABB"[k]+"AB"[l]);}
const full=(1n<<54n)-1n,A=Array.from({length:12},(_,i)=>Array(i===11?3:2).fill(0n)),cls={};
S.forEach((s,j)=>{let k=1n<<BigInt(j);cls[Y[j]]=(cls[Y[j]]??0n)|k;for(let i=0;i<11;i++)A[i][s>>i&1]|=k;A[11][w.reduce((a,v,i)=>a+v*(s>>i&1),0)%3]|=k;});
const actual=S.findIndex((s,j)=>Y[j]==='BAA');
function solve(center,arbitrary,idx){
 const a0=center?cls[Y[idx]]:0n, initial=center===2?(full^a0)|(1n<<BigInt(idx)):full,groups=center?[a0,full^a0]:Object.values(cls),mask=(arbitrary?4095:2047),memo=new Map;
 if(center&&!a0)throw Error('no centered output');
 function same(x){if(!x)return true;return groups.some(m=>(m&x)===x);}
 function f(U,V,R,b){const X=U|V;if(same(X))return true;if(!b)return false;
 // Some two distinct answers differ in too few unread coordinates, even if they all were read.
 const key=(U<<72n)|(V<<18n)|BigInt((R<<4)|b);
 if(memo.has(key))return memo.get(key);
 const avail=[];for(let i=0;i<12;i++)if(R>>i&1)avail.push(i);
 let score=(m)=>{let n=0;while(m){m&=m-1n;n++;}return n;};
 let opts=avail.map(i=>[i,A[i].map(p=>[U&p,(V&p)|(U&(full^p))])]);
 opts.sort((a,b)=>Math.max(...a[1].map(([u,v])=>score(u|v)))-Math.max(...b[1].map(([u,v])=>score(u|v))));
 for(let [i,a] of opts)if(a.every(([u,v])=>f(u,v,R^(1<<i),b-1))){memo.set(key,true);return true;}
 memo.set(key,false);return false;
 }
 let b=1;while(b<=12&&!f(initial,0n,mask,b))b++;
 return [b,memo.size];
}
const actualIdx=S.indexOf(1+8*4+64*3+512);console.log({name:Y[actualIdx],tritWorst:solve(false,true,0),tritAllGood:solve(1,true,actualIdx),tritActual:solve(2,true,actualIdx)});
A[11]=[0n,0n];for(let j=0;j<S.length;j++){const s=S[j],p=(s^(s>>3)^(s>>6)^(s>>9))&1;A[11][p]|=1n<<BigInt(j);}
console.log({binaryAllGood:solve(1,true,actualIdx),binaryActual:solve(2,true,actualIdx),binaryWorst:solve(false,true,0)});
```
