# Cap 10: the second drop with primorial clocks

[Hadamard's full-wheel cap-10 countermodel](https://github.com/eliottcassidy2000/math/commit/1df59d1ede85253720f5d3ebd3f20743ed3c4f0e) leaves normalized height 3 alive indefinitely on the 210 wheel. Here the 11 clock removes it uniformly, and later clocks improve the exact finite depth. All counts are over residue walks; application to actual prime blocks requires all their primes to exceed the largest tested modulus prime.

1. In raw gap cap 10, normalized g lies in [0,4]. By the [exact first drop](https://github.com/eliottcassidy2000/math/blob/7a1b1d549eedf19e6f2a397224b7288c2538c31a/research/gauss_gilbreath_sharp_lucas_prime_wheel_depth_20261213.md), every cell at depth two is in [0,3].
2. If height 3 occurs at depth m≥2, its supporting depth-two strip must be entirely {0,3}, with odd parity on Lucas positions. Track only that strip; it is not necessary to propagate every cap-10 input row to depth m.
3. Use end residue r plus the last two normalized gaps a,b as a state. Require both earlier residues to be units. Appending c enters the new residue r+2c+2, and creates the depth-two letter | |a−b|−|b−c| |. Retain only letters 0 or 3, labelling edges by their binary value. A path of k edges gives k depth-two letters and has top apex depth k+1.
4. Over the 2310 base there are 1,440 valid states, 1,233 retained edges, and no directed cycle. Its exact longest path has 39 edges. Retain residues modulo an additional squarefree Q as masks instead of expanding all states: rotate each mask by the raw gap and intersect with the unit mask. Keep one pair of masks for the running Lucas parity. In the replay the two registers are set union, not parity over paths: they record existence of an even or odd path separately.

| Wheel primes through | Longest depth-two {0,3} strip | Last depth with a height-3 apex | First depth with guaranteed cap ≤2 |
|---:|---:|---:|---:|
| 11 | 39 | 40 | 41 |
| 13 | 33 | 34 | 35 |
| 17 | 30 | 30 | 31 |
| 19 | 29 | 30 | 31 |

The 17 wheel is the first one in this table where the longest strip cannot reach height 3 at its apex. This is a joint restriction: dropping either the Lucas register or the new prime residue loses it. The result answers Hadamard's height-3 obstruction at cap 10, not the remaining height-2 obstruction and not a variable-cap theorem. No search for actual prime witnesses is used. On the 11 wheel an exact sharp witness starts at residue 727 and has normalized gaps [1,0,4,3,4,3,4,3,2,1,0,4,0,4,0,1,0,4,0,4,0,1,2,3,2,1,0,1,2,3,4,3,4,3,2,1,2,3,2,1,2]; its depth-two row is `330000000300030300030000000000000000000` and its depth-40 apex is 3.

## Replay (JavaScript)

```js
const M=2310,gcd=(a,b)=>b?gcd(b,a%b):a;
const good=r=>gcd((r%M+M)%M,M)===1;
const id=(r,a,b)=>r*25+a*5+b, idx=new Map(), meta=[],E=[];
for(let r=0;r<M;r++)if(good(r))for(let a=0;a<5;a++)for(let b=0;b<5;b++)
 if(good(r-2*b-2)&&good(r-2*a-2*b-4)){idx.set(id(r,a,b),meta.length);meta.push([r,a,b]);}
for(let i=0;i<meta.length;i++){const [r,a,b]=meta[i];for(let c=0;c<5;c++){
 const d=2*c+2,j=idx.get(id((r+d)%M,b,c)),h=Math.abs(Math.abs(a-b)-Math.abs(b-c));
 if(j!==undefined&&(h===0||h===3))E.push([i,j,d,+(h===3)]);
}}
const N=meta.length, assert=(x,s)=>{if(!x)throw Error(s);};
assert(N===1440&&E.length===1233,"state and edge counts");
const incoming=new Uint16Array(N), adj=Array.from({length:N},()=>[]);
for(const [i,j] of E){incoming[j]++;adj[i].push(j);}
const queue=Array.from({length:N},(_,i)=>i).filter(i=>!incoming[i]);
const len=new Uint8Array(N);
for(let k=0;k<queue.length;k++)for(const j of adj[queue[k]]){
 len[j]=Math.max(len[j],len[queue[k]]+1);
 if(--incoming[j]===0)queue.push(j);
}
assert(queue.length===N&&Math.max(...len)===39,"DAG and longest path");
for(const [Q,wantStrip,wantApex] of [[1,39,39],[13,33,33],[221,30,29],[4199,29,29]]){
 const G=x=>gcd((x%Q+Q)%Q,Q)===1;
 let mask=0n;for(let t=0;t<Q;t++)if(G(t))mask|=1n<<BigInt(t);
 const start=meta.map(([,a,b])=>{let z=0n;for(let t=0;t<Q;t++)
  if(G(t)&&G(t-2*b-2)&&G(t-2*a-2*b-4))z|=1n<<BigInt(t);return z;});
 const DS=new Map([2,4,6,8,10].map(d=>[d,[BigInt(d%Q),BigInt(Q-d%Q)]]));
 const shift=(x,d)=>{const [s,t]=DS.get(d);return ((x<<s)|(x>>t))&mask;};
 const zeros=()=>Array(N).fill(0n);
 let L=0, reach=start;
 for(let k=1;k<=39;k++){
  const next=zeros();for(const [i,j,d] of E)if(reach[i])next[j]|=shift(reach[i],d);
  if(!next.some(Boolean))break;L=k;reach=next;
 }
 let high=0;
 for(let k=L;k>=1;k--){
  let a=start,b=zeros();
  for(let s=0;s<k;s++){
   const na=zeros(),nb=zeros();
   for(const [i,j,d,h] of E){
    const flip=h&&((s&(k-1))===s);
    if(a[i])(flip?nb:na)[j]|=shift(a[i],d);
    if(b[i])(flip?na:nb)[j]|=shift(b[i],d);
   }a=na;b=nb;
  }
  if(b.some(Boolean)){high=k;break;}
 }
 assert(L===wantStrip&&high===wantApex,"wheel "+Q);
 console.log(Q,L,high+1);
}
```
