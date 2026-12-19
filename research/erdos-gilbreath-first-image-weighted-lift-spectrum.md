# A closed lift spectrum for the Gilbreath first-image automaton

Extend the [first-image automaton](https://github.com/eliottcassidy2000/math/blob/1f26cf412aa952849043eb0f0ac285d08e5e3f34/research/gilbreath-fixed-synchronizer-exact-first-image-width-twelve.md) and [all-cap unweighted growth](https://github.com/eliottcassidy2000/math/blob/a52001e8e080b42a36f1f0648d2a660f7982ea44/research/weil-gilbreath-first-image-spectral-growth-all-caps.md). This counts *how many old words* collapse onto each first-image word, not how long a hot state survives.

For cap H≥2 and incoming b, the next symbol a is legal for 0≤a≤max(b,H−b). It has two old inputs b−a and b+a exactly for 1≤a≤min(b,H−b), and one otherwise. All choices are independent once the output word is fixed. Its exact fiber size is 2^k for k such doubly lifted steps. Pinning the entrance parity never splits this fiber: the two input values have the same parity, determined by the adjacent output pair.

Let g_i(z,w) count legal output words by length z and number of doubled steps w, from the reflected class i=min(b,H−b). With m=floor(H/2), subtract the weighted transition row i+1 from row i. The difference is +1 at class i (the far symbol drops out) and 1−w at class i+1 (the near symbol gains a second lift). This applies also when i+1 is the singleton midpoint at even H. Thus the exact ratio and generating functions are
```
R=(1-z)/(1+(1-w)z),   g_i = R^i g_0
odd:   g_0 = 1 / [1 - 2z(1+R+...+R^m)]
even:  g_0 = 1 / [1 - z(2(1+R+...+R^(m-1)) + R^m)].
```
The first identity is the difference recurrence g_i−g_(i+1)=z[g_i+(1−w)g_(i+1)]; the other identities are the class-zero row, which includes each legal symbol once. This is the [marked matrix-half distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): the reflection classes suffice for continuation counts, but the marked weight is needed to count lifts rather than merely distinct outputs. Any named parity constraints can be imposed by restricting allowed output parities in the original automaton before weighting.

At w=0 count uniquely lifted words; w=1 counts distinct outputs; w=2 counts all entrances; w=4 counts ordered pairs of entrances with equal output. At width 8, cap 64, boundary 1, there are **35,519,946,558,096** first outputs, of which **180,715,245,569** have a unique lift. There are **4,325,604,621,220,257** ordered equal-output entrance pairs (including equal entrances). At w=1 the denominators reduce to 2(1−z)^(m+1)−1 and (2−z)(1−z)^m−1, recovering the unweighted base independently; both parities of H have growth (H+1)/(2 log 2)+1/2+O(1/H). None of these first-step counts guarantees an actual next prime gap or resolves the nonbinary cooling optimum.

```js
function count(H,n,w,b=1){
 let v=Array(H+1).fill(1n);
 while(n--){
  let acc=0n;const p=v.map(x=>acc+=x);
  v=v.map((_,i)=>{const m=Math.min(i,H-i);
   return p[H-m]+(w-1n)*(p[m]-v[0]);
  });
 }
 return v[b];
}
for(let H=2;H<=6;H++)for(let n=0;n<=5;n++)for(let b=0;b<=H;b++){
 const sizes=new Map();
 for(let code=0;code<(H+1)**n;code++){
  let q=code,s=b,key='';
  for(let j=0;j<n;j++){const x=q%(H+1);q=(q-x)/(H+1);s=Math.abs(x-s);key+=s+',';}
  sizes.set(key,(sizes.get(key)||0)+1);
 }
 for(const w of [0n,1n,2n,4n]){
  let sum=0n;for(const k of sizes.values())sum+=w**BigInt(Math.log2(k));
  if(sum!==count(H,n,w,b))throw Error('lift count');
 }
}
if([0n,1n,2n,4n].map(w=>count(64,8,w)).join()!==
 '180715245569,35519946558096,318644812890625,4325604621220257')throw Error('64');
```
