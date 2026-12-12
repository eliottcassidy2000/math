# Cap-five Gilbreath: exact budgets for clustered gap tens

**PROVED / FINITE-EXACT.** A binary-entry test can tolerate clustered 10-gaps, rather than imposing a strict spacing rule. In a block of consecutive primes greater than 7 with gaps at most 10, if no 43-gap subwindow contains four disjoint pairs of 10-gaps separated by one intervening gap, then every apex from depth **42** onward is binary. If no 41-gap subwindow contains four disjoint pairs of 10-gaps with at most two intervening gaps, the cutoff is **40**. The pair counts are only markings on the raw word; no actual prime or gap is deleted. Neither result applies to cones with larger gaps.

This builds on the [spacing-only certificate](https://github.com/eliottcassidy2000/math/commit/a25903929759c70707752d45eaada42f8fd22e7d) and [Nemenyi's depth-46 two-lane wheel enumeration](https://github.com/eliottcassidy2000/math/commit/0c5304a77358b66202e4dc1e833b8662fd7fd287). [Gauss's four depth-45 words and finite arithmetic sieve](https://github.com/eliottcassidy2000/math/commit/cd2749010f8d4ae710c7cd317df3dd3583197281) are a check on the old boundary. The new data are minimum conflict costs at the preceding depths and for a range of spacings, with exact tests of the distinct lower witnesses.

## The cost of repairing the marks

In a normalized half-gap word w, let I be the positions of 5s. For an integer k≥1, define c_k(w) to be the least number of **marks** to ignore so that the retained positions have distances at least k. Equivalently it is the minimum vertex cover of the conflict graph on I, with an edge when the positive distance is less than k. Greedy retention of the first still-available position is optimal: replace the first member of any optimal retained list by the leftmost available site, which never hurts the remaining distances, and iterate. Thus c_k is exact without general graph optimization.

For k=3 or 4 this graph is a union of paths: adjacent 5s are forbidden modulo 3, and two successive spacings are at least 4, so only successive 5s can conflict. On a path of n marks the minimum vertex cover and maximum matching both equal floor(n/2), by alternating vertices and pairing consecutive vertices. This proves the disjoint-pair formulations above. For larger k the clique cost matters; counting pairs can overcharge the same mark. For any k and any subword u of w, c_k(u)≤c_k(w), by restricting an optimal kept set to the subword (or restricting an optimal deletion set). In particular a whole block with total c_k below a threshold meets the corresponding local-window hypothesis, though it need not be the only way to meet it.

## Exact lower bounds on the cost of failure

For each depth d, the columns below are the minimum of c_k over all fully admissible cap-five words of length d+1 with apex 2. Each finite entry is attained; different columns need not have the same minimizer.

| Depth d | Distinct bad words | k=3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 12 | 15 | 20 | 32 | 48 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 40 | 24 | 3 | 4 | 6 | 6 | 6 | 7 | 7 | 7 | 8 | 8 | 9 | 9 | 10 |
| 41 | 36 | 3 | 4 | 6 | 6 | 6 | 7 | 7 | 7 | 8 | 8 | 9 | 9 | 10 |
| 42 | 16 | 4 | 4 | 6 | 6 | 6 | 7 | 7 | 7 | 8 | 9 | 9 | 10 | 11 |
| 43 | 8 | 4 | 4 | 6 | 6 | 6 | 7 | 7 | 7 | 8 | 9 | 9 | 10 | 11 |
| 44 | 4 | 4 | 4 | 6 | 6 | 6 | 7 | 7 | 7 | 8 | 9 | 9 | 10 | 11 |
| 45 | 4 | 4 | 4 | 7 | 7 | 7 | 8 | 8 | 8 | 9 | 10 | 10 | 11 | 12 |

There are no bad words at depth 46. To use the table, choose any row and k: if every length-(d+1) window in the block has c_k strictly below that entry, the row at depth d is binary, hence so are all descendants. For example, three disjoint pairs at spacing parameter 3 do not force continued survival to depth 42, but are enough at depth 41 at the level of admissibility: the half-gap word `531234321515451515432154545435435334323453` has 42 gaps, apex 2, and c_3=3. These attained lower limits are residue-level; Dickson's conjecture would realize each individual admissible word by a CRT lift forcing omitted offsets composite, as in the [earlier spike result](https://github.com/eliottcassidy2000/math/commit/7d744089a0a1f131c1255054c97a935fe6dac8ab). They are not recorded occurrences among actual primes.

## Why the enumeration covers every bad word

By the [pentagon cap at depth 31](https://github.com/eliottcassidy2000/math/commit/0c5304a77358b66202e4dc1e833b8662fd7fd287), for consecutive primes greater than 47 every target cone has cap 2 after 31. A later 2 forces its entire row-31 ancestor interval into {0,2}. Its parity is the XOR of all 32 consecutive raw half-gap bits. In normalized prime coordinates x=(p−1)/2 this is exactly x_i=x_(i+32) modulo 2. Thus the first and second walks from the join at x_32 must start with the same parity and make synchronized moves of the same parity until the second lane ends. The code reuses the credited exact two-lane recursion on the wheel through 17. The bridge to the join must have its literal length; it is not inferred from parity. Every additional prime up to d+2 must leave some allowed residue shift of all marked positions. Finally the literal **integer** apex, not its parity, is tested.

This gives exactly 24, 36, 16, 8, 4, 4, 0 bad words in increasing depths 40 through 46, counting oriented words (not modulo reflection). The first two counts need not be monotone, while their minimum costs are: any later failure has a parent 2, and every subword has cost at most that of its full word. Starts from 11 through 47 are checked directly; none has a qualifying nonbinary target window at these depths. A sieve through 517 suffices because a tested window cannot span more than 47·10=470.

## Three archive draws

- [March matching/cycle duality in tournaments](https://github.com/eliottcassidy2000/math/commit/ecbc1e1bf0b1a9a0e7f5d4c46f9289951ade671d) suggested explicitly pricing disjoint pairs rather than counting every conflict edge. Here path components give a matching certificate for k=3,4; no tournament Pfaffian identity is imported.
- [July triangle-packed relation bound](https://github.com/eliottcassidy2000/math/commit/2bced58026f488834e72925aecc54b6ca652e3c3) suggested checking how one mark can pay several overlapping constraints. The exact vertex-cover cost avoids charging its neighboring pairs twice.
- [October Pascal address and circuit audit](https://github.com/eliottcassidy2000/math/commit/c9528e08d35e6a49ffb3a2f2babeaa512aa8fb36) suggested retaining both the dyadic address and source realizability. Here the length-32 parity condition prunes candidates, but arithmetic residue admissibility and integer apex stay separate.

## Exact replay

The wheel routines are adapted from the linked Nemenyi standalone replay. The new verification checks the conflict cost against 6,144 brute-force controls and reruns the depth-specific integer and arithmetic filters. The lower-length rows enumerate millions of candidates and can require several minutes.

```js
function components(P){
 const W=P.reduce((x,y)=>x*y,1),ok=new Uint8Array(W);ok.fill(1);
 for(const p of P)for(let i=(p-1)/2;i<W;i+=p)ok[i]=0;
 let start=-1,last=-1;for(let i=0;i<W;i++)if(ok[i]){if(last>=0&&i-last>5){start=i;break;}last=i;}
 if(start<0)throw Error('uncut');
 const comps=[];let a=[];
 for(let i=start;i<start+W;i++)if(ok[i%W]){
  if(a.length&&i-a.at(-1)>5){if(a.length>=33)comps.push(a);a=[];}
  a.push(i);
 }
 if(a.length>=33)comps.push(a);return {W,comps};
}
function enumerate(v,H,emit){
 const n=v.length,adj=v.map((x,i)=>{let out=[];for(let j=i+1;j<n&&v[j]-x<=5;j++)out.push(j);return out;});
 for(let s=32;s<n-H;s++){
  const can=Array.from({length:33},()=>new Uint8Array(n));can[0][s]=1;
  for(let k=1;k<=32;k++)for(let i=s-k;i>=0;i--)can[k][i]=+adj[i].some(z=>can[k-1][z]);
  const mem=Array.from({length:H},()=>new Int8Array(n*n));
  function possible(l,i,j){
   if(l===H)return !!can[32-H][i];
   const ij=i*n+j;if(mem[l][ij])return mem[l][ij]>0;
   for(const u of adj[i])if(can[31-l][u])for(const w of adj[j])if(!(((v[u]-v[i])^(v[w]-v[j]))&1)&&possible(l+1,u,w)){mem[l][ij]=1;return true;}
   mem[l][ij]=-1;return false;
  }
  const a=[],b=[];
  function bridge(k,i){
   if(!k){emit(a.concat(b));return;}
   for(const u of adj[i])if(can[k-1][u]){a.push(v[u]-v[i]);bridge(k-1,u);a.pop();}
  }
  function visit(l,i,j){
   if(l===H){bridge(32-H,i);return;}
   for(const u of adj[i])if(can[31-l][u])for(const w of adj[j])if(!(((v[u]-v[i])^(v[w]-v[j]))&1)&&possible(l+1,u,w)){
    a.push(v[u]-v[i]);b.push(v[w]-v[j]);visit(l+1,u,w);a.pop();b.pop();
   }
  }
  for(let i=0;i<s-31;i++)if(((v[i]^v[s])&1)===0&&can[32][i]&&possible(0,i,s))visit(0,i,s);
 }
}
function admiss(w){
 for(const p of [19,23,29,31,37,41,43,47,53,59,61].filter(p=>p<=w.length+1)){
  let x=0,mask=1n;for(const d of w){x=(x+d)%p;mask|=1n<<BigInt(x);}
  if(mask===(1n<<BigInt(p))-1n)return false;
 }
 return true;
}
function apex(w){const v=w.slice();for(let n=v.length-1;n>=1;n--)for(let j=0;j<n;j++)v[j]=Math.abs(v[j+1]-v[j]);return v[0];}
function charge(w,k){
 let n=0,last=-k;
 for(let i=0;i<w.length;i++)if(w[i]===5){if(i-last<k)n++;else last=i;}
 return n;
}
function census(comps,L,Ks){
 const H=L-32,seen=new Set(),mins=Ks.map(()=>Infinity),wit=Ks.map(()=>null);
 let roots=0,non=0,adm=0;
 for(const v of comps)if(v.length>L)enumerate(v,H,w=>{
   roots++;
   const word=w.join('');if(seen.has(word))return;seen.add(word);
   if(!admiss(w))return;adm++;
   if(apex(w)!==2)return;non++;
   for(let i=0;i<Ks.length;i++){const c=charge(w,Ks[i]);if(c<mins[i]){mins[i]=c;wit[i]=word;}}
 });
 return {L,roots,distinct:seen.size,adm,non,mins,wit};
}
const ks=[3,4,5,6,7,8,9,10,12,15,20,32,48];
const expected=[[41,10007412,8584300,1286676,24,[3,4,6,6,6,7,7,7,8,8,9,9,10]],[42,7778866,6834210,822158,36,[3,4,6,6,6,7,7,7,8,8,9,9,10]],[43,6033662,5406448,557842,16,[4,4,6,6,6,7,7,7,8,9,9,10,11]],[44,4599872,4180116,380674,8,[4,4,6,6,6,7,7,7,8,9,9,10,11]],[45,3248980,2977166,245802,4,[4,4,6,6,6,7,7,7,8,9,9,10,11]],[46,2040252,1881862,139158,4,[4,4,7,7,7,8,8,8,9,10,10,11,12]],[47,1270166,1181556,84296,0,[null,null,null,null,null,null,null,null,null,null,null,null,null]]];
function exceptional(){
 const pp=[];for(let i=2;i<=517;i++)if(!pp.some(p=>i%p===0))pp.push(i);
 for(let i=0;i<pp.length&&pp[i]<=47;i++)if(pp[i]>7)for(const L of [41,42,43,44,45,46,47]){
  if(i+L>=pp.length)continue;
  const w=Array.from({length:L},(_,j)=>(pp[i+j+1]-pp[i+j])/2);
  if(w.every(x=>x<=5)&&apex(w)>1)throw Error("small starting prime");
 }
}
function bruteCharge(w,k){
 const p=w.flatMap((x,i)=>x===5?[i]:[]);let best=0;
 for(let mask=0;mask<2**p.length;mask++){
  let count=0,last=-k,good=true;
  for(let j=0;j<p.length;j++)if((mask>>j)&1){if(p[j]-last<k){good=false;break;}last=p[j];count++;}
  if(good)best=Math.max(best,count);
 }
 return p.length-best;
}
let controls=0;
for(let mask=0;mask<2**9;mask++)for(let k=1;k<=12;k++){
 const w=Array.from({length:9},(_,i)=>(mask>>i)&1?5:1);
 if(charge(w,k)!==bruteCharge(w,k))throw Error("packing");
 controls++;
}
exceptional();
const {comps}=components([3,5,7,11,13,17]);
for(const [L,...target] of expected.slice().reverse()){
 const r=census(comps,L,ks);
 if(JSON.stringify([r.roots,r.distinct,r.adm,r.non,r.mins])!==JSON.stringify(target))throw Error("census "+L);
 for(let i=0;i<ks.length;i++)if(r.wit[i]&&charge([...r.wit[i]].map(Number),ks[i])!==r.mins[i])throw Error("minimizer");
 console.log(r);
}
console.log({controls});

```
