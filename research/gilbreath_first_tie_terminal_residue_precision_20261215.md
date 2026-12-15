# One terminal residue can replace the pre-tie comparison signs

This changes the observation budget in the [minimum terminal-tie sign certificate](https://github.com/eliottcassidy2000/math/blob/0d79b35d0f6c7bef3b0eba25203eb476a0bdd737/research/gilbreath_terminal_tie_minimum_sign_certificate_20261215.md). Keep the earlier prefix, name the first right-edge tie, and supply **only the terminal label modulo one fixed M**, not the full modular diagonal. Asking to recover the label is stronger than asking for the apex after a known tie: all candidates already merge at the tie and therefore give the same apex. No assumption of primality or oddness is needed for candidate replacements.

## Exact precision test

Reverse the folds from the named zero. For each current value u, the two possible predecessors at the previous driver A are A+u and, if nonnegative, A−u. At the input retain only integers greater than the previous label. This gives precisely the terminal fiber C. Write x for the reference terminal label. The tie and its residue identify x exactly iff no nonzero |y−x| for y in C is divisible by M. In a finite endpoint census, take the union of these differences; a universal modulus is one dividing none of them.

There is an unconditional reason why mod 4 gives **no new restriction**. From an anchored 2-then-odd tape, every cell strictly to the right of the odd wall is even after the first fold. The first terminal tie lies strictly before the apex, so the drivers used after the input are all even. Starting from the specified tie zero, induction shows that every reverse value is even until the input label step, and A+u and A−u are then identical modulo 4. This remains true on the input label step even though A is odd. Thus every candidate label agrees mod 4. If the actual maximum distance in the endpoint census is D, a sufficient modulus satisfies M/gcd(M,4)>D/4. The exact divisor test can be better than this height estimate.

## Consecutive-prime replay: largest prime 224743

The seed 2,3,5,7,11 is fixed as in the sign-only protocol. For zero-based endpoints 5–20,000, all 19,996 first ties exist. The largest terminal fiber has 125 increasing integer candidates. There are 244 distinct positive distances between a reference and an alternative within its fiber; the largest is 1320 (186569 versus 187889).

| Terminal modulus M | Ties uniquely decoding the label without any extra signs | Total optimal extra signs over all endpoints |
|---:|---:|---:|
| 1 or 4 | 1,713 | 32,980 |
| 6 | 7,890 | 14,598 |
| 30 | 18,008 | 1,988 |
| 64 | 18,170 | 1,826 |
| 128 | 19,646 | 350 |
| 210 | 19,980 | 16 |
| 512 | 19,992 | 4 |
| 1024 or 2310 | 19,996 | 0 |

The smallest fixed modulus ≥2 that works at every tested endpoint is **193**. The smallest even one is 386 and the smallest multiple of the 210 wheel is 630. At 210 the sixteen surviving competitors are each unique and lie exactly 420 above the respective reference; one pre-tie comparison suffices at each. For example 25541 and 25961 both fit its tie at depth 47. These counts compare marked signs, not total encoded bits; the tie location, endpoint residue and seed have their own costs. Nor does naming the first tie give a method to predict it.

This is not the same question as [recovering the apex from the entire modular diagonal](https://github.com/eliottcassidy2000/math/blob/4d3395b63d70791c9ffc10fd0e2638c7bab3b788/research/ramanujan_gilbreath_signfree_terminal_single_progression_20261215.md) or [erasing ties while retaining strict signs](https://github.com/eliottcassidy2000/math/blob/b88263095721d7095844e4cc3deeae22c8a26274/research/gilbreath_terminal_radius_erasing_all_ties_20261215.md). It isolates what one residue mark buys once the terminal tie is known. Nothing here extends the observed range or proves Gilbreath.

## Exact replay

Maintain A[j] as the depth-j value on the previous right edge. Compute the new edge in place using saved old A[j−1] as driver. Store drivers through the first tie, enumerate C, then use the distance test. For the last table column, on each surviving y run its edge through the strict pre-tie comparisons; store one mask of its disagreements. The extra-sign optimum is the smallest hitting set of these masks (duplicate or superset masks can be deleted). The following standalone code reproduces the table and least moduli.

```js
const L=20000,N=330000,B=new Uint8Array(N+1),P=[];
for(let p=2;p<=N;p++)if(!B[p]){
 P.push(p);for(let j=p*p;j<=N;j+=p)B[j]=1;
}
const A=new Int32Array(L+1),D=new Set(),mods=[1,4,6,30,64,128,210,512,1024,2310];
const counts=mods.map(m=>[m,0,0]);
let maxC=0;
function hit(xs){
 const first=[...new Set(xs)];
 const xs0=first.filter(x=>!first.some(y=>x!==y&&(x&y)===y));
 const memo=new Map();
 function f(v){
  if(!v.length)return 0;
  const k=v.join();if(memo.has(k))return memo.get(k);
  let z=v[0],best=v.length;
  while(z){const bit=z&-z;z^=bit;best=Math.min(best,1+f(v.filter(x=>!(x&bit))));}
  memo.set(k,best);return best;
 }
 return f(xs0);
}
for(let n=0;n<=L;n++){
 let x=P[n],old=A[0],t=0,ds=[],sign=[];A[0]=x;
 for(let j=1;j<=n;j++){
  if(!t)ds.push(old);
  const d=x-old,v=A[j];x=Math.abs(d);A[j]=x;old=v;
  if(!t){if(!d)t=j;else sign.push(Math.sign(d));}
 }
 if(n<5)continue;if(!t)throw Error("missing tie");
 let C=new Set([0]);
 for(let j=t-1;j>=0;j--){
  const z=new Set();for(const u of C){z.add(ds[j]+u);if(ds[j]>=u)z.add(ds[j]-u);}C=z;
 }
 const alternatives=[];
 for(const y of C)if(y>P[n-1]&&y!==P[n]){
  const d=Math.abs(y-P[n]);D.add(d);if(d%4)throw Error("mod 4");
  let z=y,mask=0n;
  for(let j=0;j<t-1;j++){
   const h=z-ds[j];z=Math.abs(h);if(Math.sign(h)!==sign[j])mask|=1n<<BigInt(j);
  }
  if(!mask)throw Error("missing separation");
  alternatives.push([d,mask]);
 }
 maxC=Math.max(maxC,alternatives.length+1);
 for(const s of counts){
  const masks=alternatives.filter(([d])=>d%s[0]===0).map(y=>y[1]);
  if(!masks.length)s[1]++;s[2]+=hit(masks);
 }
}
function least(step){for(let m=Math.max(2,step);;m+=step)if(![...D].some(d=>d%m===0))return m;}
console.log(P[L],maxC,D.size,Math.max(...D),least(1),least(2),least(210),counts);
```
