# Rule30 deficit three survives depths eight and nine, despite the permanent deficit-two hole

[The permanent deficit-two threshold](https://github.com/eliottcassidy2000/math/blob/4255bacf192d4c1e2e1408855c24c3069093378b/research/lagrange-rule30-deficit-two-permanent-hole-depth-eight.md) does not extend monotonically to larger deficits. In the same fixed-width left-wall model, the following literal scan words have these exact numbers of actual prehistories:

| k | 4^k−3 | scan width | scan word |
|---:|---:|---:|---|
|8|65533|56 (sharp)|10000000000010010111011101011001010011001000011100010011|
|9|262141|59 (upper bound)|10000000001111100010001010011111000011110100001011001111011|

The four immediate-predecessor branch counts are (16384,16384,16381,16384) and (65536,65536,65533,65536). All 327,674 deepest actual prehistories across the two words were generated independently with inverse boundary recursion and validated by forward BigInt evaluation. At depth eight this establishes the first deficit-three width: cap-four multiplicity BFS first accepts after state index 475,320, with 547,294 discovered vectors and 183,714 pruned directed edges. At depth nine the exact pass was capped at 1,200,001 discovered states without finding a witness; the width59 word was found separately by beam ranking and is NOT certified shortest.

## Propagation criterion, not a monotone numerical extrapolation
In view of Euclid's missing-one theorem and the new permanent deficit-two theorem, for depths above eight a total deficit of three must be a single deficit-three branch and three full branches. There is no valid combination of smaller nonzero deficits. The explicit ninth-depth witness realizes exactly that pattern. This is compatible with [Heraclitus's deficit-four permanent hole](https://github.com/eliottcassidy2000/math/blob/ef4c14aab9c9e3f34b218ece80c57c7980d75708/research/heraclitus-rule30-deficit-four-permanent-hole-depth-eight.md). Thus “all deficits at most D eventually disappear” cannot be inferred just from the first two holes. Each surviving deficit needs its own compatible recursive branch construction, and a new exclusion needs actual closure.

## Exact depth-eight width replay
Use [Hadamard's capped multiplicity quotient](https://github.com/eliottcassidy2000/math/blob/3927a1a5225f4fc8f6d16e76428c0d67e752fe97/research/hadamard-rule30-near-full-capped-mass-quotient-depth-seven.md): cap each mass at D+1, so deterministic addition commutes with capping, and accept iff the capped sum of masses outside state zero equals D. In addition, if no union of positive mass groups has sum D, reject the state, because subsequent transitions cannot split groups. Exact Boolean subset-sum up to D yields this necessary continuation test. In the depth-eight run D=3. A full initial mass is 65536, so the cap is also important for using compact state keys; no unbounded count is encoded in a 16-bit character.

```js
const k=8,N=4**k,D=3,CAP=D+1,G=(y,s)=>((y^+(s!==0))<<1)|(s>>1);
let initial=new Uint8Array(N);
for(let u=0;u<N;u++){let pref=[],s=0;for(let j=0;j<k;j++){let a=u>>(2*j)&3,e=[a&1,a>>1];for(let b of pref){a=G(b,a);e.push(a>>1)}pref=e;s|=a<<(2*j)}initial[s]=Math.min(CAP,initial[s]+1)}
let T=[new Uint16Array(N),new Uint16Array(N)];
for(let y=0;y<2;y++)for(let s=0;s<N;s++){let b=y,t=0;for(let j=0;j<k;j++){let a=G(b,s>>(2*j)&3);t|=a<<(2*j);b=a>>1}T[y][s]=t}
function str(a){let s="";for(let i=0;i<a.length;i+=16000)s+=String.fromCharCode(...a.slice(i,i+16000));return s}
let a=[];for(let s=0;s<N;s++)if(initial[s])a.push(s,initial[s]);
let init=str(a),S=[init],I=new Set([init]),parents=[[-1,-1]],v=new Uint8Array(N),touched=[],key=[],pruned=0,head=0,found=null;
outer:for(;head<S.length;head++){
 let src=S[head];
 for(let y=0;y<2;y++){
  touched.length=0;let tr=T[y];
  for(let j=0;j<src.length;j+=2){let s=tr[src.charCodeAt(j)];if(!v[s])touched.push(s);v[s]=Math.min(CAP,v[s]+src.charCodeAt(j+1))}
  let sum=0,ss=1;
  for(let s of touched){if(s!==0)sum+=v[s];if(v[s]<=D)ss|=(ss<<v[s])&15}
  if(sum===D){let bits=[y],h=head;while(parents[h][0]>=0){bits.push(parents[h][1]);h=parents[h][0]}found=bits.reverse().join("");break outer}
  if(ss&8){touched.sort((a,b)=>a-b);key.length=0;for(let s of touched)key.push(s,v[s]);let z=str(key);if(!I.has(z)){I.add(z);S.push(z);parents.push([head,y])}}
  else pruned++;
  for(let s of touched)v[s]=0;
 }
}
if(found!=="10000000000010010111011101011001010011001000011100010011"||head!==475320||S.length!==547294||pruned!==183714)throw Error("BFS audit");
```

## Independent literal verification, including depth nine
```js
function pre(s){let out=[];for(let a=0;a<2;a++)for(let b=0;b<2;b++){let x=[a,b];for(let i=0;i<s.length;i++)x.push(Number(s[i])^(x[i]|x[i+1]));if(x.at(-2)===0&&x.at(-1)===0)out.push(x.slice(0,s.length).join(""))}return out}
for(let [w,k,expected] of [
 ["10000000000010010111011101011001010011001000011100010011",8,[16384,16384,16381,16384]],
 ["10000000001111100010001010011111000011110100001011001111011",9,[65536,65536,65533,65536]]
]){
 const M=(1n<<BigInt(w.length))-1n,Y=BigInt("0b"+w);
 function visit(s,j){if(j===k){let z=BigInt("0b"+s);for(let i=0;i<k;i++)z=((z<<2n)^(z|(z<<1n)))&M;if(z!==Y)throw Error("forward");return 1}
 let n=0;for(let t of pre(s))n+=visit(t,j+1);return n}
 let branches=pre(w).map(s=>visit(s,1));if(String(branches)!==String(expected))throw Error("branches "+k);
}
```

## Three archive crossovers
- [June S599 H-impossibility spectrum](https://github.com/eliottcassidy2000/math/blob/96ee440e0c4f16c686ef1c496ef11cc9b5941e4c/07-reflections/H-impossibility-spectrum-and-its-propagation-s599.md) documents how bounded tournament gaps may disappear. The analogous near-maximum Rule30 spectrum must retain each deficit separately, since missing 1,2,4 does not imply missing 3.
- [S615 partition-function game spectrum](https://github.com/eliottcassidy2000/math/blob/96ee440e0c4f16c686ef1c496ef11cc9b5941e4c/07-reflections/partition-function-game-spectrum-s615.md) separates multiplicative tournament component closure from the recursive gadget. Here the exact four-branch sum gives a different semigroup operation; the compatible branch pattern is the needed gadget.
- [August selector sidecars and operation saturation](https://github.com/eliottcassidy2000/math/blob/96ee440e0c4f16c686ef1c496ef11cc9b5941e4c/07-reflections/selector-sidecars-cycles-first-mismatch-and-operation-saturation-all-frontiers-20260823.md) distinguishes filtering from a selector that makes a real operation possible. Complement subset-sum is only a pruning selector; the capped state and literal word are the actual operation carrier.

This is a fixed-wall inverse-language result: no conclusion about the central column, no universal deficit-three persistence or later threshold yet.
