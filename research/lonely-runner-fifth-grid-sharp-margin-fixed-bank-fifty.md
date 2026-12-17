# Keeping the sharp 41/512 margin costs exactly fifty normalized time probes

The [sharp margin](https://github.com/eliottcassidy2000/abstract-structures/blob/83ed4d05cc41df744736be3ed40f0631e4dde880/research/lonely-runner-nine-mover-five-grid-sharp-margin-41-over-512.md) for the nine-mover family surviving the first four dyadic grids is 41/512 on the fifth. The [five-probe normalized bank](https://github.com/eliottcassidy2000/math/blob/ec84e82d7d1259bf6e69d25d0e522a63802211f3/research/lonely-runner-fifth-grid-normalized-probe-banks-five-and-seven.md) only promises the original 32/512. Keeping the full sharp margin instead needs **50 fixed normalized time probes**, with exactly **36 optimal banks**. Lowering the requested score by one to 40/512 needs **eight**, with a unique optimal bank. The 38/512 and 39/512 optima are the same eight. At 38 there are no forced individual times, despite uniqueness of the optimal bank.

## Exact normalized certificates

At 38, 39 and 40 use odd numerators 41,59,69,87,169,187,197,215. At 41 one optimal bank is:
```
11, 15, 25, 29, 39, 41, 45, 47, 51, 53, 55, 57, 59, 69, 73, 75, 77, 81, 83, 87, 89, 99, 103, 113, 117, 125, 131, 139, 143, 153, 157, 167, 169, 173, 175, 181, 183, 187, 197, 199, 201, 203, 209, 211, 215, 217, 227, 231, 241, 245
```

Take the same six normalized seeds and all 2^15 lifts modulo 512, retaining the full common integer tuple in each lift. For each lift, form the set of time sign-pairs whose score meets the requested margin. A fixed bank is a hitting set of these supports. Keep distinct inclusion-minimal supports: at 41 there are 163,274 distinct supports and 238 inclusion-minimal ones. Exactly 36 singleton supports force their respective times into every bank. The other 202 minimal supports need exactly 14 more, with 36 choices. An exact branching certificate checks this latter cost: branch on the first unhit support, and prune only if a greedy packing of pairwise disjoint remaining supports exceeds the remaining budget. Exhausting the first feasible depth makes the optimal bank count exact, after deduplication. An independent direct distance calculation for the displayed 50-time bank found worst score numerators 41,43,41,41,43,41 across the six seeds.

Do not confuse this with a bank fixed in original time coordinates. Undo the normalization on the time coordinate using the same common odd speed dilation. Without a tuple-dependent dilation **all 128 sign-pairs are necessary** at threshold 41: one tuple has a unique qualifying pair, and multiplying all speeds by odd units moves that unique pair transitively through the odd pairs. Also, losing one time adversarially at threshold 41 cannot be guaranteed even with the full bank, because a singleton witness is possible.

## Replay

```js
const seeds=[[127,11,15,27,100,29,84,46,51,76,73,57,40,8,24],[1,11,113,27,100,29,84,46,77,76,73,57,8,40,24],[1,117,113,27,100,29,84,46,77,76,73,57,8,40,24],[127,11,15,101,100,99,84,46,51,76,55,71,40,24,8],[127,117,15,101,100,99,84,46,51,76,55,71,40,24,8],[1,117,113,101,100,99,84,46,77,76,55,71,40,24,8]];
const exact=(seeds,d)=>{
const bad=Array.from({length:512},(_,v)=>{let s=0n;for(let i=0;i<128;i++){const x=v*(2*i+1)%512;if(Math.min(x,512-x)<d)s|=1n<<BigInt(i)}return s});
const all=(1n<<128n)-1n,E=new Set;
for(const S of seeds){let vals=[0n];for(const v of S)vals=vals.map(x=>x|bad[v]).concat(vals.map(x=>x|bad[v+256]));for(const v of vals)E.add(all^v);}
const bits=u=>{let a=[];for(let i=0;i<128;i++)if(u>>BigInt(i)&1n)a.push(i);return a};
const B=[...E].map(x=>[x,bits(x)]).sort((a,b)=>a[1].length-b[1].length);
if(B[0][0]===0n)return null;
const M=[];for(const [v,t] of B)if(!M.some(([w])=>(v&w)===w))M.push([v,t]);
const forced=M.filter(([v,t])=>t.length===1).map(([v,t])=>t[0]);
const rest=M.filter(([v,t])=>t.length>1);
const h=A=>{let used=0n,k=0;for(const [m] of A)if(!(m&used)){used|=m;k++}return k};
let best=null,n=0, cutoff=0, solutions=new Set;
function dfs(A,b){n++;if(!A.length){solutions.add(b.slice().sort((a,b)=>a-b).join());if(!best)best=b;return}if(b.length+h(A)>cutoff)return;
 const F=A[0][1].map(i=>[i,A.filter(([u])=>!(u>>BigInt(i)&1n))]).sort((a,b)=>a[1].length-b[1].length);
 for(const [i,O] of F)dfs(O,b.concat(i));
}
for(cutoff=h(rest);!best;cutoff++)dfs(rest,[]);
return {d,unique:E.size,minimal:M.length,forced:forced.map(x=>2*x+1),best:best?.map(x=>2*x+1),rest:rest.map(([v,t])=>t.map(x=>2*x+1)),n,optimal:solutions.size,lb:h(rest)};};
for (const d of [38,39,40,41]) {
 const x=exact(seeds,d);
 const got=[x.forced.length+x.best.length,x.optimal];
 if(got.join()!==(d===41?"50,36":"8,1"))throw Error(JSON.stringify(got));
 if(d===41&&[x.unique,x.minimal,x.forced.length,x.best.length].join()!=="163274,238,36,14")throw Error("sharp");
 console.log(d,got,x.forced.concat(x.best).sort((a,b)=>a-b));
}
```

This is a sharp compression law for the specified five-grid family, not an upper bound on its continuous loneliness or a clearance of the full conjecture.
