# Depth-three cap staircase: cap five is exactly seven through a trillion

Follow [the 1155 cap-nine wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/c7498d876d22b8edb768f9b46cc3ed1e6b052e29/abstract-concepts/gilbreath-depth-three-positive-cap-nine-wheel-cutoff.md) and [the sharp bounded cap-nine record](https://github.com/eliottcassidy2000/math/blob/7547d5db2c911283f3a6663ca506ed9b366807be/research/weil-gilbreath-cap-nine-sharp-nine-through-ten-billion.md). Here the cap applies to every participating half-gap of actual consecutive odd primes. Row 3 means three applications of absolute consecutive differencing to the half-gap row. The run consists of positive multiples of three.

## Full wheel staircase

For start primes >11, keep (u,a,b,c), where u is the terminal prime divided by 2 in Z/1155 and a,b,c are the last three half-gaps. Keep a state if the four occupied sites are units and D(a,b,c)=||a−b|−|b−c|| has prescribed residue R mod3. Append d in [1,H] only if the next site stays a unit, D(b,c,d) has the same residue and differs from D(a,b,c). Exactly these edges certify successive positive third-row multiples of three in the wheel. The finite directed graph is acyclic for every H≤9. Its longest walk lengths are:
```
H    R=0   R=1   R=2   max
1     -     -     -     0
2     0     -     -     0
3     0     0     0     0
4     0     0     0     0
5     8     0     0     8
6    10     2     0    10
7    14     7     0    14
8    27     7     6    27
9    28     9     6    28
```
Here '-' means no state, '0' means no positive-length walk. Starts 3,5,7,11 have no positive run under these caps, checked directly.

The maximal R=0 words for cap five, six, seven are unique and palindromic, each nested into the next:
```
51545154515
6515451545156
37651545154515673
```
Cap eight jumps to 27, with two reversed words (one is 848781518151876267848784812373). Cap nine reaches 28 by one additional gap. Each maximum has an admissible witness for every prime, verified up to the number of selected addresses. Thus the staircase is exact as an unbounded wheel/admissibility statement and conditionally sharp for genuine consecutive primes under Dickson, by the CRT composite-fence argument in the linked earlier card. It is an unconditional upper bound for the actual prime model (with the cap).

## Actual cap-five sharpened through 10^12

For H=5, the unique 8-run word uses offsets
```
0,10,12,22,30,40,42,52,60,70,72,82.
```
Its six admissible starting residues modulo 2310 are 547,757,1009,1219,1471,1681. The CRT through 29 gives 142,560 starts modulo 6,469,693,230. For starts 2001..10^12, exactly 22,035,047 marks occur, of which 1,405 survive sieving selected sites by all primes below 2,000. Exact trial division rejects 1,404 (largest selected-first rejection divisor 909,409); only 851,676,545,497 makes all twelve selected values prime. Its skipped address at offset 24 is also prime, so it fails adjacency. Starts at or below 2,000 were checked directly; none realizes even all twelve selected values.

The length-seven catalog has exactly two words, namely the two endpoint truncations 5154515451 and 1545154515, six marked phases each. A separate scan through 10^11 finds one genuine witness, and verifies that its first occurrence is at 21,166,309,007. Its consecutive prime list is
```
21166309007,21166309009,21166309019,21166309027,21166309037,
21166309039,21166309049,21166309057,21166309067,21166309069,21166309079.
```
The raw and differenced rows are
```
1 5 4 5 1 5 4 5 1 5
4 1 1 4 4 1 1 4 4
3 0 3 0 3 0 3 0
3 3 3 3 3 3 3
```
Exact independent trial division confirms all eleven primes. Every skipped even offset between them has a proper divisor; in increasing address order the divisors are
```
3,53,5,3,11,3,5,3,7,89,3,3,11,5,3,17,3,5,3,23,57991,3,3,7,5,3.
```
Thus the actual maximum is **exactly seven for participating half-gaps ≤5 and starts ≤10^12**. This is not a proof with unbounded starts, a cap-eight or cap-nine improvement, or a proof of Gilbreath's left wall.

## Reproducible finite certificate

The following plain JS enumerates maximal paths (and specified shorter lengths) and performs exact CRT + trial division. All integers below the cap are within safe integer range. Trial division uses a sieve of all primes up through 1,000,001, not a probable-prime test.

```js
const W0=1155, D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c));
const U=x=>[3,5,7,11].every(p=>x%p!==0);
function graph(H,R){
 let G=new Map;
 for(let u=0;u<W0;u++)if(U(u))
 for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)for(let c=1;c<=H;c++){
  if(!U(u-c)||!U(u-c-b)||!U(u-c-b-a)||D(a,b,c)%3!==R)continue;
  let L=[];
  for(let d=1;d<=H;d++)if(U(u+d)&&D(b,c,d)%3===R&&D(b,c,d)!==D(a,b,c))
   L.push(1000*((u+d)%W0)+100*b+10*c+d);
  G.set(1000*u+100*a+10*b+c,L);
 }
 return G;
}
function maxwalk(G){
 let memo=new Map,active=new Set;
 function h(x){if(memo.has(x))return memo.get(x);
  if(active.has(x))throw Error('cycle');active.add(x);
  let m=0;for(let y of G.get(x))m=Math.max(m,1+h(y));
  active.delete(x);memo.set(x,m);return m;
 }
 let m=-1;for(let x of G.keys())m=Math.max(m,h(x));return m;
}
function catalog(H,R,L){
 let G=graph(H,R),out=new Map;
 function rec(v,w,k,s){
  if(!k){if(!out.has(w))out.set(w,new Set);out.get(w).add(s);return;}
  for(let u of G.get(v))rec(u,w+(u%10),k-1,s);
 }
 for(let v of G.keys()){
  let w=String(v%1000),s=(Math.floor(v/1000)-[...w].reduce((z,c)=>z+ +c,0)+W0)%W0;
  rec(v,w,L,s);
 }
 return out;
}
const expected=[[-1,-1,-1],[0,-1,-1],[0,0,0],[0,0,0],[8,0,0],[10,2,0],[14,7,0],[27,7,6],[28,9,6]];
for(let H=1;H<=9;H++)for(let R=0;R<3;R++)
 if(maxwalk(graph(H,R))!==expected[H-1][R])throw Error('wheel');
const flag=new Uint8Array(1000002),ps=[];
for(let p=2;p<flag.length;p++)if(!flag[p]){ps.push(p);for(let j=p*p;j<flag.length;j+=p)flag[j]=1;}
function least(n){for(let p of ps){if(p*p>n)return 0;if(n%p===0)return p;}throw Error('bound');}
function scan(w,phase,X){
 let o=[0];for(let g of w)o.push(o.at(-1)+2*+g);
 let os=new Set(o),A=[...phase].map(s=>{let a=2*s%1155;return a%2?a:a+1155;});
 let W=2310;
 for(let p of [13,17,19,23,29]){
  let B=[];for(let a of A)for(let j=0;j<p;j++){let b=a+j*W;if(o.every(x=>(b+x)%p))B.push(b);}
  A=B;W*=p;
 }
 const block=ps.filter(p=>p>=31&&p<2000);
 const tab=block.map(p=>{let a=new Uint8Array(p);for(let x of o)a[(p-x%p)%p]=1;return a;});
 let tested=0,live=0,allPrime=[],adj=[],maxReject=0,small=[];
 function inspect(n,recordSmall=false){
  for(let x of o){let d=least(n+x);if(d){if(!recordSmall)maxReject=Math.max(maxReject,d);return;}}
  let missing=[];for(let x=2;x<o.at(-1);x+=2)if(!os.has(x)&&!least(n+x))missing.push(x);
  if(recordSmall){small.push([n,missing]);return;}
  allPrime.push([n,missing]);if(!missing.length)adj.push(n);
 }
 for(let a of A)for(let n=a;n<=X;n+=W){if(n<=2000)continue;tested++;
  let ok=true;for(let i=0;i<block.length;i++)if(tab[i][n%block[i]]){ok=false;break;}
  if(!ok)continue;live++;inspect(n);
 }
 for(let n=3;n<=2000;n+=2)inspect(n,true);
 return {w,classes:A.length,tested,live,allPrime,adj,maxReject,small};
}
for(let [L,X] of [[8,1e12],[7,1e11]])for(let [w,phase] of catalog(5,0,L))console.log(scan(w,phase,X));
```
For seven cells the output records: each word has 221,616 CRT classes; 3,425,464/3,425,413 tested marks and 501/506 sieve survivors. The first word has no all-prime mark; the second has two, namely 582,826,031 (skips +8) and 21,166,309,007 (no skips). The small start 11 for the second word selects primes but skips eight primes; actual adjacency fails. Directly checking starts 3,5,7,11 in the real sequence is also independent of this catalog.
