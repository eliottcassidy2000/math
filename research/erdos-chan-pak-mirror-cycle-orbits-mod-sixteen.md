# A mod-16 formula for full Hamilton-path counts under a tournament mirror

**Status:** PROVED congruence for full counts; finite-exact residue census. Not a coverage theorem for [Chan–Pak 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

The [even mod-eight intersection rule](hardy-chan-pak-even-self-converse-mod-eight-cycle-intersection.md) cancels every disjoint mirror pair of cycles. The next bit needs two genuinely different interactions: nonfixed orbits of disjoint two-cycle packings, and a disjoint mirror pair that can coexist with a fixed cycle through the middle.

Let a tournament have an involutive anti-automorphism α. It acts on directed cycles by relabelling followed by reversal, and on sets of vertex-disjoint cycles by acting on each cycle. Use only odd cycles of length at least 3. Define:
* F: number of fixed cycles.
* I and D: number of two-element cycle orbits whose two cycles intersect or are disjoint, respectively.
* P: number of two-element orbits on unordered vertex-disjoint two-cycle packings.
* R: number of choices of a D-orbit and a fixed cycle vertex-disjoint from both its members.

Then the **full** directed Hamilton-path count h satisfies
```
h ≡ 1 + 2F + 4I + 8(D+P+R)  (mod 16).
```
In particular h ≡ 1+2F+4I modulo 8, including odd order. At even order F=R=0. Every self-converse tournament admits a reversing involution: the group of automorphisms has odd order, as any involutive automorphism would exchange the endpoints of an edge. In the group including anti-automorphisms an involution therefore exists in the other coset by Cauchy's theorem. An anti-involution cannot fix two vertices.

## Proof

The [Grinberg–Stanley odd-cycle expansion](https://arxiv.org/html/2307.05569#S7) gives h = Σ_k 2^k c_k, where c_k counts unordered packings of k vertex-disjoint odd directed cycles of length at least 3. Thus c_1 = F+2I+2D. Every fixed directed odd cycle contains the unique fixed vertex of α, since an involution on its odd vertex set must have a fixed point. Consequently distinct fixed cycles cannot appear together in a packing. A fixed two-cycle packing is exactly a D-orbit, so c_2=D+2P. A fixed three-cycle packing must have one fixed cycle and one disjoint two-element orbit, so c_3 ≡ R modulo 2. Truncate after k=3 and substitute. As a small check with the three-cycle term present, the ordinal sum of three directed triangles has h=27. Exchange the outside triangles by a converse bijection and reflect the middle one. Then (F,I,D,P,R)=(1,0,1,1,1).

## Exact residue threshold and gap cross-check

Prescribing the canonical reversing involution and enumerating compatible labelled tournaments requires 2^(m²) boards on 2m vertices and 2^(m²+m) boards on 2m+1. Each orbit of unordered vertex pairs has one free choice, including each internal mirror arc. This covers every self-converse tournament up to relabelling. Independent Hamilton-path DP and cycle enumerations agree modulo 8 and 16 on all **4,695** boards of orders 1 through 7.

Even order first reaches all four allowed residues 1,5,9,13 modulo 16 at order 6. Odd order first reaches all eight odd residues at order 7, so a mod-16 filter alone cannot rule out a numerical target there. These residue spectra are stable thereafter within each parity: add one universal source at the front and one universal sink at the back, exchanged by the mirror, which preserves h.

The same census contains neither exact count 7 nor 21. As a self-converse-only cross-check without a vertex cutoff, [Busch's lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) is h ≥ 5^((n−1)/3) for strong tournaments. Strong components form a linearly ordered chain with all intercomponent arcs directed forward and its Hamilton counts multiply. A mirror reverses that chain and matches equal factors. At a squarefree target those matched factors must be 1, so a single central self-converse strong component carries the target. Busch bounds its order by 4 for 7 and by 6 for 21; both are within the replay. This cross-check is not a new exclusion in the unrestricted problem.

## Sharp one-seam test (December 19 follow-up)

Reversing the internal arc of one mirror pair **never changes D**: every cycle gained or lost uses that seam, so its mirror also uses it and they intersect. There is also an exact signed derivative, complementing the [local even-path mod-eight rule](chan-pak-odd-mirror-seam-signed-even-path-response.md). Range over gained and lost directed odd cycles through the seam, assigning each sign +1 or −1. For each such cycle C, multiply its sign by 2h(T−V(C)) and sum. This is exactly the full path-count change: the odd-cycle packings affected by reversal each contain exactly one cycle using the seam, and their other cycles lie in its complement. The complement is unchanged between the boards. This allows a local computation at all precisions, with complementary path counts weighted rather than discarded.

At fixed owner, **eight vertices are necessary and sufficient** for one seam reversal to change the full count by 8 modulo 16 while leaving both F and I exactly unchanged. Necessity is a finite check over all 6,995 labelled seam edges of the signing cubes through order seven. For sufficiency use canonical pairs (0,1),(2,3),(4,5),(6,7); in the lexicographic orbit-representative ordering of the replay use mask 3111 and flip bit 7, reversing (2,3). Full counts 441 and 417 have F=0, I=62 and D=6 on both sides, and P changes 18→15. The effect comes solely from moving two-cycle packings, not a change in individual cycle-orbit counts.

Replay (Node):
```js
function census(n, masks) {
 const m=n>>1, V=(1<<n)-1;
 const al=i=>i===2*m?i:i^1;
 const reps=[];
 const seen=new Set();
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++){
  const id=u*n+v, a=al(u), b=al(v), jd=Math.min(a,b)*n+Math.max(a,b);
  if(seen.has(id))continue; seen.add(id);seen.add(jd);reps.push([u,v]);
 }
 let hist={}, checked=0, rows={};
 for(const q of masks ?? Array.from({length:1<<reps.length},(_,i)=>i)){
  const A=new Int32Array(n);
  const put=(u,v)=>A[u]|=1<<v;
  for(let i=0;i<reps.length;i++){
   let [u,v]=reps[i]; if(q>>i&1)[u,v]=[v,u];
   put(u,v);put(al(v),al(u));
  }
  const dp=new Int32Array((1<<n)*n);
  for(let u=0;u<n;u++)dp[(1<<u)*n+u]=1;
  for(let s=1;s<=V;s++)for(let u=0;u<n;u++)if(dp[s*n+u]){
   for(let z=A[u]&~s;z;z&=z-1){const b=z&-z, v=31-Math.clz32(b);dp[(s|b)*n+v]+=dp[s*n+u];}
  }
  let h=0; for(let u=0;u<n;u++)h+=dp[V*n+u];
  const cycles=[],loc=new Map();
  function key(L){const k=L.indexOf(Math.min(...L));return L.slice(k).concat(L.slice(0,k)).join(",");}
  function go(L,s){
   const w=L[0], u=L[L.length-1];
   if(L.length>=3 && L.length%2 && A[u]>>w&1){loc.set(key(L),cycles.length);cycles.push({L,s});}
   for(let v=w+1;v<n;v++)if((A[u]>>v&1)&&!(s>>v&1))go([...L,v],s|1<<v);
  }
  for(let u=0;u<n;u++)go([u],1<<u);
  const mate=cycles.map(({L})=>loc.get(key(L.map(al).reverse())));
  let F=0,I=0,D=0,P=0,R=0;
  for(let i=0;i<cycles.length;i++){
   if(mate[i]===i)F++;
   if(mate[i]>i){
    if(cycles[i].s&cycles[mate[i]].s)I++;
    else {
     D++;
     for(let f=0;f<cycles.length;f++)if(mate[f]===f && !(cycles[f].s&(cycles[i].s|cycles[mate[i]].s)))R++;
    }
   }
   for(let j=i+1;j<cycles.length;j++)if(!(cycles[i].s&cycles[j].s)){
    const a=Math.min(mate[i],mate[j]), b=Math.max(mate[i],mate[j]);
    if(i<a||(i===a&&j<b))P++;
   }
  }
  if((h-1-2*F-4*I)%8 || (h-1-2*F-4*I-8*(D+P+R))%16)throw Error([n,q,h,F,I,D,P,R]);
  hist[h]=(hist[h]??0)+1;checked++;rows[q]={h,F,I,D,P,R};
 }
 return {n,checked,reps,rows,counts:Object.keys(hist).map(Number),res:Array.from(new Set(Object.keys(hist).map(x=>+x%16))).sort((a,b)=>a-b)};
}
let tested=0;
for(let n=1;n<=7;n++){
 const {reps,rows,...report}=census(n); console.log(report);
 for(const [q,r] of Object.entries(rows))for(let j=0;j<reps.length;j++){
  if((reps[j][0]^1)!==reps[j][1]||(+q>>j&1))continue;
  const t=rows[+q|(1<<j)];tested++;
  if(t.D!==r.D||(r.F===t.F&&r.I===t.I&&((r.h^t.h)&8)))throw Error("small seam");
 }
}
const {rows}=census(8,[3111,3111^128]);
if(tested!==6995||JSON.stringify(rows[3111])!=='{"h":441,"F":0,"I":62,"D":6,"P":18,"R":0}'||
 JSON.stringify(rows[3111^128])!=='{"h":417,"F":0,"I":62,"D":6,"P":15,"R":0}')throw Error("seam witness");
```
