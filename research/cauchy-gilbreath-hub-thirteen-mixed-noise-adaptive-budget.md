# Exact adaptive hub-digit budgets for mixed lies and erasures

In the fixed thirteen-return fiber, with primes 307 and 359 exact and physical digits read at most once, the named order can be verified with **six adaptive reads under one wrong report plus one flagged erasure**. Six is necessary. The corresponding fixed bank needs eight. Pure erasures need exactly 2+h adaptive reads for h=0,1,2,3; four erasures cannot be survived even if every physical digit may be queried.

| Wrong reports | Flagged erasures | Exact fixed budget | Exact adaptive budget |
|---:|---:|---:|---:|
| 0 | 0 | 2 | 2 |
| 0 | 1 | 4 | 3 |
| 0 | 2 | 6 | 4 |
| 0 | 3 | 8 | 5 |
| 1 | 0 | 6 | 5 |
| 1 | 1 | 8 | 6 |

All of these distinguish the marked target from the other 270 candidates; no reconstruction of arbitrary orders is claimed.

## Lower bounds

The two disjoint mismatch sets in the [known one-lie audit](https://github.com/eliottcassidy2000/math/blob/01714f2421f3263a8876f2babab55c1f820ab61b/research/littlewood-gilbreath-hub-thirteen-noisy-digit-audit.md) force at least five adaptive reads with one lie. For a quick proof, the clean target path must hit each of the disjoint sets twice, else the corresponding rival can follow with one lie. If it has only four reads, change its last reply to that rival's value. The target could have lied just there; the rival could have lied on the preceding hit. This same transcript cannot decide. A first flagged erasure costs an extra read without supplying any distinction and leaves this lower bound intact, so one error plus one erasure needs at least six. Erasing the first h queries gives the lower 2+h with erasures alone because no single clean digit suffices.

Any rival differing in only four places can be made indistinguishable even across the full 65-digit bank once 2e+h≥4: erase h differing coordinates or all of them if fewer, then split the remaining differences between the two allowed lie budgets. The resulting full record also defeats any adaptive restriction of it. In particular no protocol can survive two lies or four erasures. Fixed-read minima follow from the [exact distance bank](https://github.com/eliottcassidy2000/math/blob/28947c7fc58bc91d84eeae41eb4a295aebab7e07/research/gilbreath-hub-thirteen-noisy-digit-order-test.md): distance t=2e+h+1 costs 2t distinct reads, attained by the nested eight-digit bank in the [fixed bank replay](https://github.com/eliottcassidy2000/math/blob/01714f2421f3263a8876f2babab55c1f820ab61b/research/littlewood-gilbreath-hub-thirteen-noisy-digit-audit.md) and its linked distance table.

## Adaptive replay

Regenerate `[w,...rivals]` using the linked [long-order census](https://github.com/eliottcassidy2000/math/blob/92cafb162907627d50916e281ce793ded43bae11/research/gilbreath-hub-thirteen-order-rigidity-from-short-window.md) through `meet` and the [compulsory-prime filter](https://github.com/eliottcassidy2000/math/blob/fc38a55d74b298f8e3f8b72ec0047053f43c5d1c/research/gilbreath-hub-thirteen-six-minimal-banks-and-one-word-read.md). The solver needs only nine available addresses and tries no rereads. Its state keeps rival bitsets A,B consistent with zero and one wrong reports, the target's spent lies t, remaining flagged erasures e, unread addresses S, and remaining query horizon h. It branches on any report 0,1,2 (even allowing an invalid binary value as the lie) and separately on an erasure when possible. The second replay verifies the resulting policy for each target and rival directly, without using the dynamic solver state.

```js
function mix(rows,I,H,E,L){
const digit=(w)=>w.flatMap(n=>[36,12,6,3,1].map((x,i)=>Math.floor(n/x)%[3,3,2,2,3][i]));
const D=rows.map(digit), M=I.map(i=>[0,1,2].map(a=>D.slice(1).reduce((s,v,j)=>s|(v[i]===a?1n<<BigInt(j):0n),0n)));
const memo=new Map(),F=(1n<<BigInt(rows.length-1))-1n;let calls=0;
function dfs(A,B,t,e,S,h){
 if(t>L)return "-";
 if(!(A|B))return "+";
 if(h<=e)return null;
 const key=[A,B,t,e,S,h].join();if(memo.has(key))return memo.get(key);
 calls++;
 for(let k=0;k<I.length;k++)if(S>>k&1){
  const U=S^(1<<k), next=[],i=I[k];
  if(e){const w=dfs(A,B,t,e-1,U,h-1);if(w===null)continue;next.push(w);}
  else next.push(null);
  let j=0;
  for(;j<3;j++){
    const C=M[k][j],w=dfs(A&C,L?((B&C)|(A&~C)):0n,t+Number(D[0][i]!==j),e,U,h-1);
    if(w===null)break;
    next.push(w);
  }
  if(j===3){const w=[i,...next];memo.set(key,w);return w;}
 }
 memo.set(key,null);return null;
}
const ans=dfs(F,0n,0,E,(1<<I.length)-1,H);return {ans,calls};
}

const rows=[w,...rivals];
if(rows.length!==271)throw Error("fiber");
const I=[10,12,13,14,15,16,19,41,44];
const dig=v=>v.flatMap(x=>[36,12,6,3,1].map((s,i)=>Math.floor(x/s)%[3,3,2,2,3][i]));
function audit(tree,L,E,H){
 let ends=0;
 function go(v,j,t,l,e,S,h){
   if(t==="+"||t==="-"){if((t==="+")!==(j===0))throw Error("bad decision");ends++;return;}
   if(!t||!h||S.has(t[0]))throw Error("broken policy");
   const [i,er,...branches]=t,U=new Set([...S,i]);
   if(e)go(v,j,er,l,e-1,U,h-1);
   for(let a=0;a<3;a++){
      const k=l-Number(a!==v[i]);
      if(k>=0)go(v,j,branches[a],k,e,U,h-1);
   }
 }
 rows.forEach((v,j)=>go(dig(v),j,tree,L,E,new Set(),H));
 return ends;
}
for(const [L,E,H] of [[0,0,2],[0,1,3],[0,2,4],[0,3,5],[1,0,5],[1,1,6]]){
 const z=mix(rows,I,H,E,L);if(!z.ans)throw Error("no policy");
 console.log({L,E,H,terminal:audit(z.ans,L,E,H)});
}
```

This separates the [punctured Fermat jet](https://github.com/eliottcassidy2000/math/blob/55afd043d7a3bd4d272d5a32a9a65f07681f1b58/research/fermat-punctured-two-digit-jet-exact-distance.md) distance calculation from the adaptive state, and uses the [Petersen face erasure](https://github.com/eliottcassidy2000/math/blob/55afd043d7a3bd4d272d5a32a9a65f07681f1b58/research/gauss-petersen-hemi-icosahedral-erasure-arithmetic.md) distinction between a named gap and an unknown error. The [marked matrix-halves card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) suggests keeping the address and comparison role explicit. This is only a finite wheel readout.
