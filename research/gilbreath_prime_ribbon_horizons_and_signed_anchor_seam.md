# Prime windows at the first persistent-ribbon memory horizon

Absolute differences act on the odd-prime half-gaps; no prime-2 wall is supplied or claimed. Depth 0 is the half-gap row. Initialize independent depth-two cells with their [centered gcd, range and Pascal-parity screens](https://github.com/eliottcassidy2000/math/blob/15eed7d11ab53063eb75de6df0a642f7be130d5a/research/gilbreath-centered-gcd-keep-holes-through-folds.md) and enforce every centered screen thereafter. “Exact” below means exact for this isolated screened cone, not the unique actual orbit of the prime gaps. Follow [persistent pairs](https://github.com/eliottcassidy2000/math/blob/6ac3856b06920322353256a3f14d4bd7456760c4/research/heraclitus_gilbreath_persistent_pair_transfer_matrix_20261215.md) and the [general sharp memory horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/14943350d7e53958d7a16716bb70ee05300063f7/abstract-concepts/gilbreath-persistent-strip-sharp-memory-horizon.md).

## The first new freedom is exactly one seam

To test width w at its first possible failure, the apex is at depth w+3, with w+2 seeds at depth two. Depth three is the first row with correlations, and it has length w+1. Form its two allowed length-w arm relations by folding the independent seeds exactly and filtering depth three. Glue those arms on their w−1 common **absolute output values**; then fold and screen the resulting whole candidate word. This is precisely the width-w relaxation in this cone: every later row fits in width w, so all later operations are exact images of the surviving tuples. Equivalently, compare against the exact depth-three words directly folded from all w+2 independent seeds at once.

The information missing at the seam can be described without enumerating *any* height. Each seed set is a bounded arithmetic progression. For a prescribed difference word d, choose signed increments e_j in {−d_j,+d_j}, counting a zero only once. Write s_0=0 and s_{j+1}=s_j+e_j. A lift exists for this sign choice precisely when the intersection of the progressions S_j−s_j is nonempty. Its lower and upper endpoints come from the ranges; its residue class comes from generalized CRT. Singletons are just intervals of width zero with modulus one. This proves the test is exponential only in word length and polynomial in integer bit length (the intermediate lcm has bit length no larger than the sum of the input modulus bit lengths). Pairwise gcd tests on the moduli detect CRT conflicts; a surviving residue still has to hit the joint interval.

To join arms while preserving a shared seed witness, record the signed increments on their shared edges, and the feasible progression for the *same shared seed height* (reanchor both shifted intersections there). Matching the signs alone is not enough: intersect the two anchor progressions. Equal signed shared increments and one common anchor are necessary and sufficient, since every shared seed coordinate is then determined. This is the distinction between a marked seam and marginal compatibility.

## Consecutive-prime counterexamples

- Width 3, depth 6: primes 277,281,283,293,307,311,313,317. The seed sets are {1,3},{2,6},{1,3,5},{0,2,4,6},{0}. The false depth-three word (1,1,1,6) folds to 5 through the actual screens; exact apex set {1,3}, ribbon {1,3,5}, actual apex 3. The left word (1,1,1) can have seed lift (1,2,1,2), the right word (1,1,6) has unique lift (6,5,6,0). Both have signed shared increments (−1,+1), but their shared anchors are 2 and 6. All left lifts have anchor 2. Matching signed increments without their anchor would leave this false word.
- Width 3 can also miss a *binary certificate*: 6211,6217,6221,6229,6247,6257,6263,6269. Exact {1}, ribbon {1,3}. The false depth-three word is (0,4,3,4).
- Width 5, depth 8: 8563,8573,8581,8597,8599,8609,8623,8627,8629,8641. The spurious word is (6,6,1,1,1,6). Its two arms can lift to (1,7,1,2,1,0) and (1,7,6,5,6,0), respectively. No full lift exists: the left lift has 7 at the first shared seed, the right forces 1. Exact {1,3}, ribbon {1,3,5}, actual 1.

## Replay

With odd primes strictly below 10,000, widths 2, 3, 4, 5 respectively lose exactness at their first possible depth in 30/1222, 35/1221, 0/1220, 1/1219 cones. All strict cases raise the maximum. They lose respectively 3, 2, 0, 0 binary certificates. Width 4's zero is only a finite observation here, not an improvement in its guaranteed horizon. Equality with the brute recursion at early depths is the width argument above, not extrapolation from these counts. Larger arithmetic cancellations or common-lift constraints at later depths are not resolved.

Larger replay below 100,000 (widths 2, 3, 4): strict supports 314/9585, 405/9584, 20/9583; increased caps 305, 387, 20; binary certificates lost 13, 14, 1. Thus width 4 also fails at its first possible depth, 7. Its first window starts at 11491 and ends at 11587, adding a false 12 to {0,2,4,6,8,10}. Its first lost binary certificate is 81013,81017,81019,81023,81031,81041,81043,81047,81049: exact {0} versus ribbon {0,2}. The spurious depth-three word (1,0,0,0,3) would require all four interior seeds to have one common height, 1 at the left endpoint and 3 at the right. Both width-four arms lift but the full word does not.

```js
function run(N=10000,W=5){
const C=new Uint8Array(N);for(let i=2;i*i<N;i++)if(!C[i])for(let j=i*i;j<N;j+=i)C[j]=1;
const p=[];for(let i=3;i<N;i+=2)if(!C[i])p.push(i);
const z=p.slice(1).map((x,i)=>(x-p[i])/2), gcd=(a,b)=>b?gcd(b,a%b):a;
const D=Array.from({length:W+4},(_,r)=>r<2?[]:z.slice(r).map((_,i)=>{
 let g=0,lo=z[i],hi=z[i],par=0;for(let j=0;j<=r;j++){let x=z[i+j];g=gcd(g,Math.abs(x-z[i]));lo=Math.min(lo,x);hi=Math.max(hi,x);if((j&r)===j)par^=x;}
 const s=new Set();if(!g)return new Set([0]);for(let a=g*(Math.floor(par/(g&-g))%2);a<=hi-lo;a+=2*g)s.add(a);return s;}));
const K=[];
for(let w=2;w<=W;w++){
 const T=w+3,st={w,T,windows:0,strict:0,strictCap:0,binary:0,first:null,firstBinary:null};
 const words=(i,l)=>{const M=new Map(),word=[];
 function walk(k,last){
   if(k===l+1){const key=word.join(',');if(!M.has(key))M.set(key,word.slice());return;}
   for(const v of D[2][i+k]){
    if(!k){walk(k+1,v);continue;}
    let d=Math.abs(last-v);if(!D[3][i+k-1].has(d))continue;
    word.push(d);walk(k+1,v);word.pop();
   }
 }walk(0,0);return M;};
 let A=words(0,w);
 for(let i=0;i<D[T].length;i++){
  const B=words(i+1,w),E=words(i,w+1),fil=new Map(),exact=new Set(),relax=new Set(),ghost=new Map();
  for(const b of B.values()){const k=b.slice(0,-1).join(',');if(!fil.has(k))fil.set(k,[]);fil.get(k).push(b.at(-1));}
  function tail(a){for(let r=4;r<=T;r++){a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));if(a.some((x,j)=>!D[r][i+j].has(x)))return null;}return a[0];}
  for(const a of E.values()){const x=tail(a);if(x!==null)exact.add(x);}
  for(const a of A.values())for(const y of fil.get(a.slice(1).join(','))??[]){const b=[...a,y],x=tail(b);if(x!==null){relax.add(x);if(!ghost.has(x))ghost.set(x,b);}}
  A=B; st.windows++;
  let act=z.slice(i,i+T+1);for(let r=0;r<T;r++)act=act.slice(1).map((x,j)=>Math.abs(x-act[j]));
  if(!exact.has(act[0])||[...exact].some(x=>!relax.has(x)))throw Error("unsound");
  if(exact.size===relax.size)continue;
  st.strict++;const e=Math.max(...exact),q=Math.max(...relax);if(e<q)st.strictCap++;
  const ex={primes:p.slice(i,i+T+2),seed:D[2].slice(i,i+w+2).map(s=>[...s]), exact:[...exact].sort((a,b)=>a-b),ribbon:[...relax].sort((a,b)=>a-b),actual:act[0],badWord:ghost.get([...relax].find(x=>!exact.has(x)))};
  st.first??=ex;if(e<=1&&q>1){st.binary++;st.firstBinary??=ex;}
 }
 K.push(st);
}
return K;
}
console.log(JSON.stringify(run(10000,5),null,2));
// Extended check: console.log(run(100000,4));
```
