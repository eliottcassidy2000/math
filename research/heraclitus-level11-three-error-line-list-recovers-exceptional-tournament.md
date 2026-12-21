# A three-error line list recognizes the exceptional order-25 tournament

Use [Euler's two-error line census](https://github.com/eliottcassidy2000/math/blob/fff28bf0d27b240465f5a215208d00e5b7b537e6/research/euler-level11-module-lines-two-error-list-decoding.md), the [triple-line radius theorem](https://github.com/eliottcassidy2000/math/blob/5e092a9d6a6ed6ec67a3709cf451e78b826211ac/research/prime-square-module-line-exact-three-error-threshold.md), and [Shannon's unmarked Sylow transfer](https://github.com/eliottcassidy2000/math/blob/840e8260ea76990bb6e6fcd3f4225e3bd4303bed/research/shannon-prime-p-square-cayley-sylow-unmarked-lift.md).

On elementary translation boards at order 25, count how many different module lines have a board within **three** physical direction flips. This number is preserved by coordinate change: GL2(5) permutes the direction slots, may reverse each slot's representative sign, and carries the entire locus for a line to that for the transported line. The exact orbit census is:

| compatible lines | GL2(5) orbit size | number of orbits | original board |
|---:|---:|---:|---|
| 1 | 96 | 1 | decomposable |
| 3 | 480 | 4 | prime |
| 4 | 480 | 3 | prime |
| 5 | 480 | 1 | prime |
| 6 | 160 | 1 | prime, exceptional |

Thus allowing all six lines does not mean the original is decomposable: it recognizes exactly the unique prime GL orbit with nontrivial stabilizer, of order 3. By the Sylow transfer this prime GL orbit is one ordinary tournament isomorphism class and its full automorphism group has order 75. The 160 boards in this row are one orbit, not 160 isomorphism classes. The orbit-size calculation for the decomposable row is only on marked elementary boards; it does not infer the full automorphism group there. The signature distinguishes the exceptional ordinary automorphism type with only the number of admissible line *loci*, without recovering a labeled board. It uses the finite level-11 translation chart and does not give a formula for all of A000568.

## Exact replay

Choose the lexicographically lesser vector of each antipodal pair. A GL matrix acts by its slot permutation and associated signs. Walk only unvisited representatives to certify the entire orbit table. Module-line distance is a minimum over the sixteen masks built by independent inner and quotient signs.
```js
const p=5,h=2,N=12,mod=x=>(x%p+p)%p; const P=[],idx=new Map();
for(let a=0;a<p;a++)for(let b=0;b<p;b++)if(p*a+b<p*mod(-a)+mod(-b)){idx.set(p*a+b,[P.length,0]);idx.set(p*mod(-a)+mod(-b),[P.length,1]);P.push([a,b]);}
const dirs=[[0,1],...[0,1,2,3,4].map(t=>[1,t])];
const bank=dirs.map(([x,y])=>Array.from({length:16},(_,m)=>P.reduce((v,[a,b],i)=>{let d=mod(x*b-y*a),k=d||(x?a:b);return v|(((((m>>((d?2:0)+Math.min(k,p-k)-1))&1)^+(k>h)))<<i)},0)));
const wt=x=>{let n=0;while(x){n++;x&=x-1}return n;};
const charts=[];for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++)for(let d=0;d<p;d++)if(mod(a*d-b*c))charts.push(P.map(([x,y])=>idx.get(p*mod(a*x+b*y)+mod(c*x+d*y))));
const D=x=>bank.filter(l=>l.some(t=>wt(t^x)<=3)).length, exact=x=>bank.some(l=>l.includes(x)),seen=new Set(),classes={};let examples=[];
for(let m=0;m<4096;m++){if(seen.has(m))continue;const o=new Set(charts.map(L=>L.reduce((v,[i,s],j)=>v|((((m>>i)&1)^s)<<j),0)));for(const x of o)seen.add(x);const key=[D(m),exact(m)?'module':'prime',o.size].join(":");classes[key]=(classes[key]??0)+1;if(D(m)===6)examples.push([m,o.size]);}
if(JSON.stringify(classes)!=='{"1:module:96":1,"3:prime:480":4,"4:prime:480":3,"5:prime:480":1,"6:prime:160":1}')throw Error("GL orbit census");
if(JSON.stringify(examples)!=='[[157,160]]'||seen.size!==4096)throw Error("exceptional orbit");

```

## Order 49: the fourth line sees cross-ratio

For p=7 the third line first occurs at radius 5, but the fourth first occurs at radius 6. At radius 5 all 70 different quadruples have empty intersection of their four balls; 21,504 boards admit exactly three lines. At radius 6:
- the 42 harmonic quadruples have exactly 5,856 boards apiece in the intersection of their balls;
- the other 28 quadruples have 6,008 boards apiece;
- the maximum number of admissible lines is five, attained by 3,360 received boards.

The identification of the two counts does not assume a cross-ratio convention. PGL2(7) is sharply triply transitive on the eight lines. After sending three points to infinity, 0, 1, the anharmonic transformations give the two sets {2,4,6} and {3,5}. Each transformed quadruple preserves the intersection count. A projective quadruple can be presented in 24 orders, so the orbit sizes are 8·7·6·3/24=42 and 8·7·6·2/24=28. The size-42 orbit is the harmonic one. The triple tests are all equivalent under projective changes, so they cannot distinguish these two different intersection counts. Cross-ratio becomes visible at the fourth module line.

For the independent complete replay at p=7 use Gray-code masks. Each line has h outside groups; maintain the number of sign-1 slots in each group after correcting the quotient representative's sign. The sum of the minority counts is exactly the distance to that locus, and the inside slots are free. One Gray step changes at most one group per line. Enumerate all four-subsets of the compatible-line mask. The returned histogram keys are the intersection counts for fixed quadruples and the values are the numbers of quadruples attaining them.

```js
function census(p){
const h=(p-1)>>1, L=p+1,pts=[],dirs=[[0,1],...Array.from({length:p},(_,t)=>[1,t])];
for(let a=0;a<p;a++)for(let b=0;b<p;b++)if(p*a+b<p*((p-a)%p)+(p-b)%p)pts.push([a,b]);
const N=pts.length,g=[],sig=[],load=new Int8Array(L*h+1),d=new Int8Array(L);
const w=Array.from({length:p+1},(_,i)=>Math.min(i,p-i));const pop=new Uint8Array(1<<L);
for(let i=1;i<pop.length;i++)pop[i]=pop[i>>1]+(i&1);
for(const [a,b] of pts)for(let i=0;i<L;i++){
 const [x,y]=dirs[i],m=((x*b-y*a)%p+p)%p,k=Math.min(m,p-m);g.push(k?i*h+k-1:L*h);sig.push(k?(m>h?-1:1):0);if(k&&m>h)load[i*h+k-1]++;
}
for(let i=0;i<L;i++)for(let j=0;j<h;j++)d[i]+=w[load[i*h+j]];
const subs=Array.from({length:1<<L},(_,m)=>{const a=[];for(let u=m;u;u=(u-1)&m)if(pop[u]===4)a.push(u);return a});
let r=h===1?1:Math.ceil((3*h*h+h)/6);let tab=[];
for(;r<=h*h;r++){
 const count=new Uint32Array(1<<L), mult=new Uint32Array(L+1);
 for(let t=0,z=0;t<2**N;t++){if(t){const i=31-Math.clz32(t&-t),bit=1<<i, start=L*i;z^=bit;const change=z&bit?1:-1;
   for(let j=0;j<L;j++){const id=g[start+j],v=load[id];const v1=v+sig[start+j]*change;d[j]+=w[v1]-w[v];load[id]=v1;}}
   let m=0;for(let j=0;j<L;j++)if(d[j]<=r)m|=1<<j;mult[pop[m]]++;
   for(const u of subs[m])count[u]++;
 }
 // Gray walk ends with its highest physical bit changed. Undo it before next scan.
 const start=L*(N-1);for(let j=0;j<L;j++){const id=g[start+j],v=load[id],v1=v-sig[start+j];d[j]+=w[v1]-w[v];load[id]=v1;}
 const hist={};for(let u=0;u<count.length;u++)if(pop[u]===4)hist[count[u]]=(hist[count[u]]??0)+1;
 tab.push([r,hist,Array.from(mult)]);
 if(!Object.hasOwn(hist,"0"))break;
}
return tab;}
const r=census(7);
if(JSON.stringify(r)!=="[[5,{\"0\":70},[5053440,10024960,1677312,21504,0,0,0,0,0]],[6,{\"5856\":42,\"6008\":28},[44352,3054752,8620416,4656960,397376,3360,0,0,0]]]")throw Error("p=7 quadruple replay");
```
