# First-25 Hamilton paths: hardening physical edge sensors

This is a different error model from [Heraclitus's adaptive XOR return faults](./heraclitus-first25-adaptive-physical-edge-touch-budgets.md). Read all 32 edge bits of the unknown size-25 Hamilton path. A named, fixed set of **trusted** physical sensors is exact; any of the other sensors can return a wrong bit or known erasure. Reusing a corrupted physical bit in several XORs supplies no independent protection.

Let t be the number of wrong bits and h the number of known erasures. Two distinct paths are distinguishable under this budget exactly when they differ on a trusted edge or on more than 2t+h total edges. Necessity in the second case follows by erasing up to h differing untrusted positions and sharing the remaining disagreements between the two histories; sufficiency is the same counting argument. Consequently the exact number of sensors to harden is
```
budget 2t+h    minimum    number of minimum banks
0 or 1        0          1
2 or 3        7          64
4 or more     8          192
```

### Why the transition is sharp

The eight path pairs at distance two induce six disjoint pairs of candidate sensors and one two-leaf star. At least seven sensors must hit them, with unique center at the star and an independent choice from each pair. That gives 64. The first three rows of the distance census are 0, 8, 19 pairs at distance at most 1, 2, 4 respectively.

A seven-sensor bank has exactly the above shape, so it cannot contain either 1–24 or 12–24. For every choice of a∈{1–3,1–8} and b∈{4–12,12–13}, there is a pair differing exactly on {a,b,1–24,12–24}. Take the two untrusted choices a,b of a seven-bank. This defeats two wrong bits or four erasures. The explicit trusted eight
```
1–3, 1–8, 2–7, 2–14, 3–6, 3–13, 4–5, 4–12
```
already separates all ten paths without consulting any untrusted return. In fact all 192 minimal banks for two wrong bits are complete clean signatures on their own. The new threshold is in trusted physical information rather than repeated queries or receiver-side coding.

```js
const E=[],A=Array.from({length:26},()=>[]);
for(let a=1;a<=25;a++)for(let b=a+1;b<=25;b++)if(Number.isInteger(Math.sqrt(a+b))){
 const i=E.length;E.push([a,b]);A[a].push([b,i]);A[b].push([a,i]);
}
const W=[];
function dfs(x,V,F,d){if(d===25){W.push(F);return;}for(let [y,i] of A[x])if(!(V>>y&1))dfs(y,V|(1<<y),F|(1n<<BigInt(i)),d+1);}
dfs(18,1<<18,0n,1);
const active=E.map((_,i)=>i).filter(i=>new Set(W.map(w=>w>>BigInt(i)&1n)).size>1);
const f=W.map(w=>active.reduce((a,i,j)=>a|(Number(w>>BigInt(i)&1n)<<j),0)), P=[];
for(let a=0;a<10;a++)for(let b=a+1;b<10;b++)P.push(f[a]^f[b]);
const pc=n=>{let k=0;for(;n;n&=n-1)k++;return k;};
function bank(d){
 let m=99,C=[];
 for(let u=0;u<1<<active.length;u++){let k=pc(u);if(k>m||!P.every(x=>pc(x)>d||x&u))continue;if(k<m){m=k;C=[];}C.push(u);}
 return [m,C];
}
const [a,X]=bank(2),[b,Y]=bank(4);
if(a!==7||X.length!==64||b!==8||Y.length!==192||Y.some(x=>P.some(p=>!(p&x))))throw Error("threshold");
```
