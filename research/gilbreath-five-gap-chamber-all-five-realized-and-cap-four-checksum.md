# All five permutations of the first observed comparison chamber occur at primes

The [first-obstruction census](https://github.com/eliottcassidy2000/math/blob/06526a44df4cca7d9673a8497859fd8ab2330d0c/research/gilbreath-five-gap-first-no-single-comparison-chambers.md) uses three genuine prime windows. The [full-chamber mod-four checksum](https://github.com/eliottcassidy2000/math/blob/260f8f4a41b4113be83c2cd18592eef251d0d920/research/gilbreath-five-gap-full-chamber-checksum-mod-four.md) inventories all five permutations. In fact neither extra permutation is synthetic: **the whole chamber occurs among consecutive primes**, with its first occurrence for every arrangement given below.

All five have bag {2,6,10,12,30} and flat sign word `-+--+---+-` (right parent minus left parent). Their first starts and apexes:
```
14,243       (6,2,30,12,10)      8
1,634,869    (10,2,30,12,6)      8
301,933      (10,6,30,12,2)     12
382,649      (12,2,30,10,6)      2
347,239      (12,6,30,10,2)      6
```
The last missing arrangement is achieved when the window starting at 1,634,869 finishes at 1,634,929. The same two raw comparisons (1,4) and (2,5) jointly recover the apex on all five. In fact that is the **unique** unordered pair of raw comparisons that works (positions numbered from one); neither can be replaced by one different raw comparison in an adaptive depth-two strategy. The observation space here is the whole actual realized chamber, not all possible prime-gap bags.

For the cap-four verdict one does not need four apex categories, only reject / pass. Nonetheless, among checks of the restricted form `(g_i+g_j)/2 mod m` with distinct positions, both m=2 and m=3 fail for **every** pair: the one cool arrangement has a hot collision. Modulus four succeeds, for example with endpoint pairs (1,5), and the least allowed **odd** modulus is five. The endpoint half-sums in the displayed order are 8,8,6,9,7; the cool class is isolated by mod 4 or 5. In contrast the three previously observed examples alone were recoverable by another mod-three sum. Thus the extra real charts change the minimum modular alphabet even before asking for exact apex recovery. This is a fixed unweighted-pair-sum test, not a lower bound for every possible nonlinear binary guard.

```js
const L=1634929,S=new Uint8Array(L+1),P=[];
for(let p=2;p<=L;p++)if(!S[p]){
  P.push(p);if(p*p<=L)for(let i=p*p;i<=L;i+=p)S[i]=1;
}
const A=[
 {g:[6,2,30,12,10],a:8,p:14243},
 {g:[10,2,30,12,6],a:8,p:1634869},
 {g:[10,6,30,12,2],a:12,p:301933},
 {g:[12,2,30,10,6],a:2,p:382649},
 {g:[12,6,30,10,2],a:6,p:347239}
];
const first=new Map(), keys=new Set(A.map(o=>o.g.join()));
for(let i=0;i+5<P.length;i++){
 let g=P.slice(i+1,i+6).map((p,j)=>p-P[i+j]).join();
 if(keys.has(g)&&!first.has(g))first.set(g,P[i]);
}
if(A.some(o=>first.get(o.g.join())!==o.p))throw Error("first starts");
const Q=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)Q.push([i,j]);
const r=([i,j],g)=>Math.sign(g[i]-g[j]);
const decides=(T,key,ans)=>T.every(x=>T.every(y=>ans(x)===ans(y)||key(x)!==key(y)));
const W=[];for(let i=0;i<Q.length;i++)for(let j=i+1;j<Q.length;j++)
  if(decides(A,x=>[r(Q[i],x.g),r(Q[j],x.g)].join(),x=>x.a))W.push([Q[i],Q[j]]);
if(JSON.stringify(W)!=="[[[0,3],[1,4]]]")throw Error("pairs");
for(const m of [2,3])if(Q.some(([i,j])=>decides(A,x=>(x.g[i]+x.g[j])/2%m,x=>x.a>4)))throw Error("smaller modulus");
for(const m of [4,5])if(!decides(A,x=>(x.g[0]+x.g[4])/2%m,x=>x.a>4))throw Error("endpoint checksum");
```
This supplement is unconditional and finite. The separate [sharp unbounded modulus law](https://github.com/eliottcassidy2000/math/blob/ce594f1ba77f5ffb6325f04c7d64be4ddf5eeb3d/research/gilbreath-five-gap-least-modulus-sharp-logarithmic-size-law.md) and [Dickson lift](https://github.com/eliottcassidy2000/math/blob/b4c0e6d6a8577def7fe6acc5adc94eb94ad38141/research/gilbreath-five-gap-conditional-consecutive-collisions-every-modulus.md) concern arbitrarily large chambers with stronger residue restrictions, not these five certified arrangements.
