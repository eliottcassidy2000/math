# The 45-row septenary witness cannot be compressed by replacing at most three rows

For the [45 balanced rows found by Lagrange](https://github.com/eliottcassidy2000/math/blob/a786172bca9889685a3252d197bab34cce1464ee/research/septenary-anchored-rainbow-45-permutation-cover.md), mark source site 7 and keep the resulting common anchor fixed. Every width-44 cover of this anchored instance must omit **at least four** of those particular 45 normalized rows. This remains true if the new rows may repeat symbols off the anchor. It does not exclude arbitrary width 44.

| Removed rows | Added rows permitted | Deletion subsets | Already impossible on one source subset | Cases left for joint completion | Successes |
|---:|---:|---:|---:|---:|---:|
|2|1|990|981|9|0|
|3|2|14,190|13,320|870|0|

Deleting just one redundant row would also give a two-delete/one-add solution by deleting and re-adding any other row. Thus that case is covered.

## Exact local test

Label each row by the symbols on the fixed seven-site anchor, and represent it as a function from the six unmarked source sites into those seven symbols. A required transport is a source subset S and equally sized target subset T. A row fills it exactly if its image set on S is T (and hence it uses distinct symbols there). The 1,715 nonempty requirements together with the automatic empty requirement are the full 1,716-cut test.

After deletions, retain the actual uncovered transports. If one source subset has k+1 uncovered distinct target subsets and only k new rows are allowed, reject immediately. For a one-row completion, each uncovered transport requires every source site inside S to take a value in T and requires pairwise distinct values on S. The exact backtracking solver intersects these domains and checks precisely the required inequalities. No injectivity is imposed outside subsets where it is needed.

For a two-row completion, choose one uncovered transport having largest source size. At least one added row must fill it and can be called the first. Enumerate **all** functions filling that transport; their values outside the selected source subset are unrestricted. Subtract what that row supplies and run the exact one-row check on the balance. This is not a local heuristic or a balanced-only search.

```js
const W="2571364 7635421 4632517 5134627 6245731 6173542 1746352 2435716 3546127 4657231 1745623 7213564 1324675 2573641 3614752 4725163 5136274 6247315 7351426 1462537 3762145 2457163 7346152 6743512 4573216 4157623 6127435 5412367 5713426 3612475 2156734 5761342 3562174 3261754 4372165 1247653 6524317 6154273 2376145 3521476 7136542 6523471 3417256 7265143 1376254".split(" ");
const pc=x=>x.toString(2).replaceAll("0","").length, I=Array.from({length:64},(_,i)=>i), J=Array.from({length:128},(_,i)=>i);
const U=I.slice(1).flatMap(i=>J.filter(j=>pc(i)===pc(j)).map(j=>[i,j])), bits=I.map(m=>I.slice(0,6).filter(i=>m>>i&1));
const img=(a,s)=>bits[s].reduce((t,i)=>t|1<<a[i],0);
const support=U.map(([i,j])=>W.reduce((v,p,k)=>img([...p.slice(0,6)].map(x=>Number(x)-1),i)===j?v|(1n<<BigInt(k)):v,0n));
if(U.length!==1715||support.some(x=>!x))throw Error("original");
const bm=W.map((_,i)=>1n<<BigInt(i));
function repair1(S){
 const d=Array(6).fill(127),e=Array(6).fill(0);
 for(const [s,t] of S)for(const i of bits[s]){d[i]&=t;e[i]|=s^(1<<i);if(!d[i])return false;}
 const order=bits[63].slice().sort((a,b)=>pc(d[a])-pc(d[b])),A=Array(6).fill(0);
 function go(k){if(k===6)return A.slice();const i=order[k];let z=d[i];
 for(const j of bits[e[i]])z&=~A[j];
 while(z){const b=z&-z;z-=b;A[i]=b;const v=go(k+1);if(v)return v;}A[i]=0;return false;}
 return go(0);
}
const injections=new Map();
function pool(s,t){
 const z=s*128+t;if(injections.has(z))return injections.get(z);
 const r=[],A=Array(6).fill(0);function go(i,L){if(i===6){r.push(A.slice());return;}
 let m=s>>i&1?L:127;while(m){const b=m&-m;m-=b;A[i]=b;go(i+1,s>>i&1?L^b:L);}}
 go(0,t);injections.set(z,r);return r;
}
let stats={r2:[0,0,0],r3:[0,0,0]},witness;
function test(R,k){
 const h=R.reduce((x,j)=>x|bm[j],0n),S=U.filter((_,i)=>!(support[i]&~h));
 const row=Array(64).fill(0);for(const [i] of S)row[i]++;
 const a=stats[k===1?"r2":"r3"];a[0]++;
 if(row.some(n=>n>k)){a[1]++;return;}
 a[2]++;
 if(k===1){const f=repair1(S);if(f)witness={R,f};return;}
 const x=S.reduce((a,b)=>pc(a[0])>pc(b[0])?a:b);
 for(const P of pool(...x)){
  const left=S.filter(([i,j])=>bits[i].reduce((v,t)=>v|P[t],0)!==j);
  const f=repair1(left);if(f){witness={R,P,f};return;}
 }
}
for(let i=0;i<45&&!witness;i++)for(let j=i+1;j<45&&!witness;j++)test([i,j],1);
for(let i=0;i<45&&!witness;i++)for(let j=i+1;j<45&&!witness;j++)for(let k=j+1;k<45&&!witness;k++)test([i,j,k],2);
if(witness||JSON.stringify(stats)!=='{"r2":[990,981,9],"r3":[14190,13320,870]}')throw Error('compression census');
console.log(stats);
```

A better upper witness will require a larger rearrangement of this starting bank, or a construction that starts somewhere else.
