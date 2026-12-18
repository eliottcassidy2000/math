# Finite prime-block cooling for gap caps 20, 22 and 24

Extend [Neményi's bounded-gap table](https://github.com/eliottcassidy2000/math/blob/5e3a41b1036eec6190c6f166af1c0bdd2903a3a60a056fd/research/gilbreath-one-two-long-gaps-caps-sixteen-through-twenty.md) and [Weil's next-width exclusions](https://github.com/eliottcassidy2000/math/blob/372e4cf56ab06909f55f309f6d5c0bda7a839b7d/research/weil-gilbreath-two-long-gap-next-depth-prime-exclusions.md). Take a block of consecutive odd primes with every ordinary gap at most 8 except at most the stated number, and require every prime in the block to be at most 10^15. The depth measures ordinary absolute differences **of the half-gap row**. A width-w hot apex would give a value >1 at depth w−1.

| Maximum ordinary gap | Allowed gaps >8 | Sharp admissible binary depth | Excluded width | Verified binary depth | Hot word orbits under reversal | CRT candidates through 37 | Through 127 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 | 2 | 38 | 31 | ≤30 | 446 | 303,122,594 | 7,207 |
| 22 | 1 | 37 | 30 | ≤29 | 161 | 138,450,183 | 4,023 |
| 24 | 1 | 42 | 33 | ≤32 | 165 | 53,069,249 | 507 |

Every candidate in the last column has a required odd integer that fails the exact base-two strong probable-prime condition. No prime claim is made from passing that condition. Starts ≤127 were separately checked against actual consecutive primes using integer trial division; none has a hot apex at any displayed width. In particular the cap-20 two-exception result also bounds the cap-18 and cap-16 two-exception cases by the same depth under this horizon. These are upper bounds, not statements that any prime block attains them.

## Independent hot-word update

A hot child must have a hot predecessor on at least one end. Track the full left and right boundary columns of the current difference triangle. Appending a height h starts a new right column at h and takes the absolute difference with the successive old right entries. The resulting top apex appends to the old left column. This is O(w) per extension rather than recomputing the full triangle. By reversing, the same update covers both ends, then admits only one of the two word orientations. Restrict the number of exceptional gaps at each step. At width w the marked partial sums exhaust no odd prime through w+1; no larger prime can be exhausted by that many sites. For starts above 127 all these necessary tests are legitimate because the marked integers exceed the test prime. Thus the generation is complete for every possible hot actual-prime word. Induction also proves that the first empty admissible width makes every wider admissible word cold.

The exact verifier restores both orientations, CRT-lifts all classes through 37, and keeps z only if the last marked prime also respects the horizon. It then applies the larger wheel and the strong compositeness test. It deliberately does not require consecutive primes in the large-start rejection branch: ruling out even the weaker condition that all marked sites are prime is sufficient.

## Replay
```js
function hotRows(c,k,max){
 const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113];
 function ok(s){for(const p of P){if(p>s.length+1)break;let a=0,nb=1;const seen=new Uint8Array(p);seen[0]=1;for(let i=0;i<s.length;i++){a=(a+s.charCodeAt(i))%p;if(!seen[a]){seen[a]=1;if(++nb===p)return false}}}return true;}
 let cur=[];const out={};
 for(let j=2;j<=c;j++)cur.push({s:String.fromCharCode(j),R:[j],L:[j],e:Number(j>4)});
 for(let w=2;w<=max;w++){
  const next=[],seen=new Set;
  function add(s,L,R,e,j){
   const b=[j];
   for(let i=0;i<R.length;i++)b.push(Math.abs(R[i]-b[i]));
   if(b.at(-1)<=1)return;
   const a=L.concat(b.at(-1)),z=String.fromCharCode(j),v=s+z,t=Array.from(v).reverse().join("");
   const p=v<t?v:t;
   if(seen.has(p))return;
   seen.add(p);if(!ok(p))return;
   next.push({s:p,L:v<t?a:b,R:v<t?b:a,e:e+Number(j>4)});
  }
  for(const {s,L,R,e} of cur){const t=Array.from(s).reverse().join("");for(let j=1;j<=(e===k?4:c);j++){add(s,L,R,e,j);if(t!==s)add(t,R,L,e,j);}}
  cur=next;
  if(cur.length<900&&w>10)out[w]=cur.map(({s})=>Array.from(s,x=>x.charCodeAt(0)));
  if(!cur.length)return {depth:w-1,out};
 }
 return {depth:null,out};
}
function exclude(words,X){
 let counts=[0,0],extra=0;const cp=[41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127];
 for(const base of words)for(const word of [base,base.slice().reverse()].filter((w,i)=>!i||w.join()!=base.join())){
  let O=[0];for(const x of word)O.push(O.at(-1)+2*x);
  function R(p){const a=new Uint8Array(p).fill(1);for(const o of O)a[(p-o%p)%p]=0;return a}
  let M=2,F=[1];for(const p of [3,5,7,11,13,17,19,23,29,31,37]){let g=[],g0=R(p);for(const a of F)for(let j=0;j<p;j++){const x=a+j*M;if(g0[x%p])g.push(x);}F=g;M*=p;}
  const gs=cp.map(R);
  for(const a of F)for(let x=a;x+O.at(-1)<=X;x+=M){if(x<=127)continue;counts[0]++;
   if(gs.some((g,i)=>!g[x%cp[i]]))continue;counts[1]++;
   if(O.every(o=>probable(x+o)))extra++;
  }
  for(let x=3;x<=127;x+=2)if(O.every(o=>prime(x+o)))extra++;
 }
 return [counts,extra];
}
function prime(y){if(y<2)return false;for(let d=2;d*d<=y;d++)if(y%d===0)return false;return true}
function probable(y){const N=BigInt(y);let d=N-1n,k=0;while(!(d&1n)){d>>=1n;k++;}
 let a=2n,b=1n;while(d){if(d&1n)b=b*a%N;a=a*a%N;d>>=1n;}if(b===1n||b===N-1n)return true;
 for(let j=1;j<k;j++){b=b*b%N;if(b===N-1n)return true;}return false;
}
const P=[];for(let n=3;n<=3000;n+=2)if(prime(n))P.push(n);
for(const [c,k,w] of [[10,2,31],[11,1,30],[12,1,33]]){
 const a=hotRows(c,k,55), row=a.out[w];
 const results=exclude(row,10**15);
 for(let i=0;P[i]<=127;i++){
  let h=P.slice(i+1,i+w+1).map((z,j)=>(z-P[i+j])/2);
  if(h.length!==w||Math.max(...h)>c||h.filter(z=>z>4).length>k)continue;
  for(let j=w-1;j;j--)for(let t=0;t<j;t++)h[t]=Math.abs(h[t]-h[t+1]);
  if(h[0]>1)throw Error("small start "+P[i]);
 }
 if(results[1])throw Error("a large translation survived");
 console.log({c,k,w,admissibleDepth:a.depth,orbits:row.length,results});
}
```
