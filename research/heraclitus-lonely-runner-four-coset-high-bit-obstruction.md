# A four-coset obstruction after charge balance and parity

The [two-coset test](https://github.com/eliottcassidy2000/math/blob/11b8b8b04a96891b27d6704f8c5d95dc124633e2/research/lonely-runner-dyadic-two-coset-exact-cover-test.md) reduces a matching to ordinary cyclic displacements. With four cosets the projected multigraph matters. This note gives a higher-bit obstruction and a 64-runner profile that is lonely on an anchored grid irrespective of nonanchor phases.

## The missing high bit

For size-four cosets assign each odd edge to its two endpoint cosets and give it a gain in Z/4: the destination slot is the source slot plus its gain. A saturated cover uses each slot once at each endpoint coset. Modulo two, assign a low bit to each source end; the resulting destination low bit is its opposite precisely when the gain is odd. Each vertex needs two ends of each low bit. **But these low bits do not suffice.** For a chosen assignment split each vertex into two low-bit clones, keeping the physical edge on the proper endpoints, and pass the carry to the high bit. If the source low bit is b and the gain representative is g∈{0,1,2,3}, the high-bit gain is floor((b+g)/2) mod 2. Each clone has degree two, so high slots lift exactly when the sum of high gains around every bipartite cycle is 0 mod 2. At each clone the high bits on the two incident edges must differ; propagating that condition gives this cycle test because every cycle is even. The same split recurses at larger powers of two.

Here is the smallest two-by-two shore calculation in this model: put two parallel edges in each cell, and allow unordered pairs of gains. Among all 10,000 cell profiles, **2,504** have total gain zero mod 4. All 2,504 pass the low-bit test; **2,440** lift. The other 64 are a single orbit under slot-origin changes at the four vertices, swapping vertices on a shore, transposing the shores (with orientation reversal), and negating all gains. A representative is
```
          first right   second right
first left    {0,1}        {0,2}
second left   {0,2}        {0,3}.
```
To see failure directly, translate all slots so the first left's zero-gain edge to the first right starts at slot 0. Its gain-one parallel edge must start at 1 or 2 (slot 3 repeats destination 0). If it starts at 1 then the first right still needs slots 1 and 3; the second left's gains 0 and 2 cannot give them with distinct odd inputs. If it starts at 2, the first left's two remaining inputs 1 and 3 collide under gains 0 and 2 at the second right. Thus the orbit is obstructed even though the projected balances hold.

## Actual 64-runner family

Take N=64, eight odd moving speeds with unoriented inverse types
`{1,3,5,9,11,17,23,29}`, and nonunit speeds of valuations 2,2,3,4,4. The exact capacity is 16+4+4+8+16+16=64. The other 50 moving speeds can be the anchor multiples 64,…,3200, safe at time 1/3264; add a stationary runner. In a saturated cover the nonunit sets are disjoint unions of cosets of size four, leaving four such cosets. Odd edges force two even and two odd leftover cosets. There are 784 possibilities for their residues modulo 16.

The eight types distribute two each into the four unoriented odd classes modulo 16. Each of the four projected cells must therefore have a different class, so the prescribed gains in that cell are forced. Exactly 192 shore choices pass that class test; 128 fail the total gain and the other 64 fall in the obstructed orbit above. Thus **every actual anchor with these safe anchors has a lonely shift**, not just the example with freely selected residual cosets. The odd speeds may be 1,49,57,39,43,53,13,35, and the nonunit nonanchors 4,12,8,16,48. One verified witness is time 154/3264, with minimum distance 1/51>1/64. This is not a proof of the general conjecture.

## Exact small replay

```js
const mod=(x,n)=>((x%n)+n)%n;
const pairs=[];for(let a=0;a<4;a++)for(let b=a;b<4;b++)pairs.push([a,b]);
function fit(g,m){
 const H=Array.from({length:4},()=>new Int8Array(m));
 function dfs(i){
  if(i===8)return true;
  const j=i>>1,l=j>>1,r=2+(j&1);
  for(let x=0;x<m;x++){
   const y=(x+g[i])%m;
   if(H[l][x]===4/m||H[r][y]===4/m)continue;
   H[l][x]++;H[r][y]++;if(dfs(i+1))return true;H[l][x]--;H[r][y]--;
  }
  return false;
 }
 return dfs(0);
}
const W=[0,1,0,2,0,2,0,3], orbit=new Set;
for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++)
for(let sl=0;sl<2;sl++)for(let sr=0;sr<2;sr++)for(let tr=0;tr<2;tr++)
for(const u of [1,-1]){
 const v=[0,1,2,3].flatMap(j=>{
  let l=(j>>1)^sl,r=(j&1)^sr;if(tr)[l,r]=[r,l];
  return W.slice(4*l+2*r,4*l+2*r+2)
   .map(z=>mod(u*z+(j&1?c:b)-(j>>1?a:0),4)).sort();
 });
 orbit.add(v.join());
}
let stat=[0,0,0,0];
for(const a of pairs)for(const b of pairs)for(const c of pairs)for(const d of pairs){
 const g=[...a,...b,...c,...d];if(g.reduce((x,y)=>x+y,0)%4)continue;
 ++stat[0];if(fit(g,2))++stat[1];
 if(fit(g,4))++stat[2];else if(orbit.has(g.join()))++stat[3];
}
if(stat.join()!=="2504,2504,2440,64"||orbit.size!==64)throw Error("lift");
const S=[1,3,5,9,11,17,23,29];let count=[0,0,0,0];
for(let a=0;a<16;a+=2)for(let b=a+2;b<16;b+=2)
for(let c=1;c<16;c+=2)for(let e=c+2;e<16;e+=2){
 ++count[0];const C=[],classes=new Set;
 for(const l of [a,b])for(const r of [c,e]){
  const k=mod(r-l,16);classes.add(Math.min(k,16-k));
  C.push(S.flatMap(s=>[s,-s]).filter(s=>(s-r+l)%16===0)
   .map(s=>mod((s-r+l)/16,4)).sort());
 }
 if(classes.size!==4||C.some(x=>x.length!==2))continue;
 ++count[1];const g=C.flat();if(g.reduce((x,y)=>x+y,0)%4)continue;
 ++count[2];if(orbit.has(g.join()))++count[3];
}
if(count.join()!=="784,192,64,64")throw Error("cosets");
```
