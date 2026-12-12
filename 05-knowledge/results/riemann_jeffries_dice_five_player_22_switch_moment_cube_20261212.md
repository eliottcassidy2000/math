# An exact 22-switch isolator for five-player dice games

December 12, 2026. In [Davis and GPT-6.2 Astra's published construction for Jeffries's Conjecture 6.27](https://github.com/1337isnot1337/solved-conjectures/blob/830dca49cbc4ed0c1908702b8ac194e28962661e/results/jeffries-hypertournaments/proof.md), a marked set of adjacent swaps transfers one win between two players in one game and changes nothing in the other games of bounded size. The source uses 120 swaps for an isolated top five-player game. Its signed transfer admits **exactly 22 swaps** in the local model below. It also yields a general moment-cube test and a lower bound at every arity. The corresponding three- and four-player counts, 4 and 10, were independently obtained and packed into dice by [Ramanujan](https://github.com/eliottcassidy2000/math/commit/b13cff402cbcbb06ea56420bb15fdb16fa04f3d5). This improves a local construction, not the minimum face count among all dice representations. Throughout this note **outsiders stay above the edited pair**. [Lagrange’s moving-spectator model](https://github.com/eliottcassidy2000/math/commit/ef34f7bfab1087691fc59ab83a1e5de45ff0a7cd) is less restricted and already reduces the triple/quadruple costs to two/six, so the count 22 is not an optimality claim in that model. Jeffries's original question appears in [his dissertation, §6.4](https://hdl.handle.net/20.500.12876/Ewpa01Ov).

## Keep the pair, the prefix, and the layer marked

Fix a target menu S of size r, a pair i,j in it, and R=S−{i,j} of size m=r−2. A switch reverses i,j when they are adjacent in a layer h, with prefix U⊆R before the pair; no outsider precedes it. Each switch has sign + for a gain to i and − for a loss. Use at most one switch in a given layer. The change in any menu containing both i,j is opposite on those two players, and zero on other players; a menu missing one of the pair is unchanged.

Define the signed layer moment M_U(k)=Σ ε h^k for switches at prefix U. If the tested menu contains exactly A⊆R of the other marked players and k outsiders, its change is
```
Σ_{V⊆A} Σ_{U⊇V} M_U(k+|A|−|V|).
```
This expands h^k∏_(v∈A)(h+1_(v∈U)); each die has exactly h preceding faces from lower layers. If at least m outsiders are available, the isolated-transfer condition is equivalent to
```
Σ_{U⊇A} M_U(k) = 1_{A=R,k=0},   |A|+k≤m .
```
Necessity follows by induction on |A|: all terms V properly contained in A have already been determined and vanish. Sufficiency follows by substitution and works even if fewer outsiders are present. For k=0, Möbius inversion says M_U(0)=s_U:=(-1)^(m−|U|). For k≥1 the equivalent Walsh test is: **the Boolean function s_U M_U(k) has degree at most k−1**. Indeed the displayed equations say M_U(k) is orthogonal to every monomial of degree at most m−k, and multiplication by the full-support Walsh sign interchanges degrees j and m−j. This is a marked matrix dictionary: one matrix row per prefix and one column per layer moment. The scalar vote alone does not expose the allowed lower-degree moment directions.

For a lower bound, already the tests with k=0 and the tests with k=1 and a single outsider suffice; thus n≥r+1 is enough for necessity here. The k=1 condition says M_U(1)=s_U times a common integer. One switch at a prefix would be at that common layer, so at most one prefix can have only one switch. Every other prefix has odd signed mass ±1 and therefore at least three switches. The exact universal lower bound in this local model is at least 3·2^(r−2)−2. Nothing in this argument rules out other edit models or a no-outsider exception.

## Explicit top-five optimum

Identify U with its bitmask in {0,…,7} on the three marked other players. At prefix 0 place the singleton with sign s_0 at offset 0. At every other prefix use normalized signs (+,+,−) at offsets (a,b,a+b), then multiply all three signs by s_U. The pairs of offsets are:
```
U = 1,2,4:   (−2,−30), (−4,−15), (−6,−10)
U = 3,5,6:   (3,40), (−5,−24), (6,20)
U = 7:       (4,45)
```
All 22 used offsets are distinct. The signed zeroth moment is the required sign and the first is zero. For the adjusted second moment, −2ab is −120 times Hamming weight of U, so it has degree one. For the adjusted cubic moment, −3ab(a+b) has degree at most two: the three sums a+b on level one total −67, on level two total 40, and on level three total 49, giving −67−2·40+3·49=0. This is its sole degree-three coefficient up to sign and scale. The lower bound is attained. Translating all offsets by 32 puts the gadget in [0,81]. More generally, common affine reindexing h→d h+c preserves the moment criterion, because the new k-th moment is a linear combination of moments of degrees 0 through k, and the adjusted zeroth column is constant.

At r=4 the 10-switch version in the replay uses offsets 0 through 12. In fact span 12 is necessary among 10-switch gadgets: move the unique singleton into the positive full-prefix cell by Boolean coordinate complementations with the corresponding overall sign, center its location, and write each other cell as a signed triple (a,b,a+b). Then the sole remaining condition is that its positive-cell product ab equals the sum of the two negative-cell products. The finite replay excludes all spans through 11 and exhibits 12.

## Simultaneous realization in one balanced set of dice

For every top r-menu and every strictly ranked pair in it, reserve the offsets of the same gadget in distinct arithmetic progressions; use step equal to one more than the gadget span. This does not require disjoint physical dice for different menus. In the corrected Jeffries baseline construction, in each progression use one interval of length D per possible unordered pair of slot positions in the r-menu, with D the source's balanced-block length. For each target menu S its distinct polynomial gives the zero fiber S; choose a single tied-order digit e_0, fixed across progressions. The layer's base index inside its interval is then the same for S and the pair in all progressions. Assign the slots in that zero fiber separately in each progression so that at e_0 its prescribed prefix U and adjacency sign occur. Such reassignment throughout the fiber is allowed by the baseline's weighted balance proof. The layer positions of one transfer are therefore a translate of the displayed stencil. Different target menus or pairs do not collide because the base polynomial or interval is distinct. Fill unused progressions with the same balanced blocks but do not switch there.

This realizes arbitrary simultaneous rankings on five-player menus while leaving every smaller menu **exactly tied**, using 22 switches per required unit transfer and a direct balanced realization. It does not claim 22 switches for arbitrary prescriptions on one menu under other allowed edits, or a global lower bound on faces.

## Three archive draws

- [Triangular conductor defect](https://github.com/eliottcassidy2000/math/commit/6e93829a8682043b0da85f7e5700b309947274b1): a degree filtration records which constraints remain at each precision. Here the moment index determines the retained Boolean degree.
- [Tate collision disks](https://github.com/eliottcassidy2000/math/commit/d96a8ddbc9190bb22bc18b3ab8468430e456eb7c): a family described by low observations can still occupy an entire marked fiber. In this transfer the unobserved directions are explicit Walsh levels, not a global descent.
- [Tournament circulation](https://github.com/eliottcassidy2000/math/commit/72faa683b784d4f7e8f3a7ece9d273fb4f20b977): a change in a comparison and a change in an entire ranking are different observables. Keep the marked pair throughout the moment filter.

## Replay

Checks 280 literal menu effects under five affine placements, all filtered moment equations, and the ten-switch span exclusion.

```js
const pop=u=>{let k=0;while(u){u&=u-1;k++;}return k;};
function T(r){
 const m=r-2,M=(1<<m)-1;
 const add=(U,x,y)=>[[U,x,1],[U,y,1],[U,x+y,-1]].map(([U,z,a])=>[U,z,a*((m-pop(U))%2?-1:1)]);
 if(r===3)return [[1,0,1],...add(0,1,2)];
 if(r===4)return [[3,0,1],...add(0,2,10),...add(1,1,8),...add(2,3,4)];
 const L=[[1,-2,-30],[2,-4,-15],[4,-6,-10],[3,3,40],[5,-5,-24],[6,6,20],[7,4,45]];
 return [[0,0,-1],...L.flatMap(([u,x,y])=>add(u,x,y))];
}
let ways=0,mom=0,lower=0,nrep=0;
for(let r=3;r<=5;r++){
 const m=r-2,M=(1<<m)-1,Q=T(r);
 if(Q.length!==3*2**m-2||new Set(Q.map(z=>z[1])).size!==Q.length)throw Error("width");
 for(let A=0;A<=M;A++)for(let k=0;k<=m-pop(A);k++){
  const ans=Q.reduce((s,[u,z,a])=>s+((u&A)===A?a*z**k:0),0);
  if(ans!==Number(A===M&&k===0))throw Error("moment");
  mom++;
 }
 for(const [bias,dil] of [[33,1],[79,2],[100,3],[103,1],[130,4]]){
  const P=Q.map(([u,z,a])=>[u,bias+dil*z,a]);if(P.some(x=>x[1]<0))throw Error("bad lattice");
  for(let v=0;v<=M*M+2*M;v++)if(pop(v)<=m){
   let val=0;
   for(const [u,h,a] of P){
    let p=BigInt(a);
    for(let z=0;z<2*m;z++)if((v>>z)&1)p*=BigInt(h+((u>>z)&1));
    val+=Number(p);
   }
   if(val!==Number(v===M))throw Error("menu transfer");
   ways++;
  }
 }
 nrep++;
}
function narrow(W){
 for(let t=0;t<=W;t++){
  const Q=[];
  for(let x=-t;x<=W-t;x++)for(let y=x+1;y<=W-t;y++){
   const z=x+y;
   if(!x||!y||!z||z<-t||z>W-t)continue;Q.push([x,y,z]);
  }
  const dis=(a,b)=>a.every(x=>!b.includes(x));
  for(const a of Q)for(const b of Q)if(dis(a,b))for(const c of Q){
   lower++;if(a[0]*a[1]===b[0]*b[1]+c[0]*c[1]&&dis(a,c)&&dis(b,c))return true;
  }
 }return false;
}
if(narrow(11)||!narrow(12))throw Error("quartet span");
console.log({ways,mom,lower,nrep});
```
