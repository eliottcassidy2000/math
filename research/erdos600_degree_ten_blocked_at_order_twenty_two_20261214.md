# Degree ten cannot block a cap-two insertion at order 22

This is a step on the [actual Erdős #600 graphs](https://conjectures.io/problems/erdos600-erdos-600-parts-i), not the cycle-trade model. In a cap-one insertion obstruction on at most 22 vertices, the maximum degree is at most eight. In particular a degree-ten root cannot be an obstruction one order beyond the [order-21 theorem](https://github.com/eliottcassidy2000/math/blob/c1139b556c0d187525fd9cae119ad92c084565a3/research/erdos600_same_order_gain_through_twenty_one_contact_matching_20261214.md). The appendix supplies an additional independent degree-eight exclusion and confirms the same-order gain at order 22.

Use the [exterior page graph](https://github.com/eliottcassidy2000/each-problem/blob/b2657d66f8228ff07dc6074c1e615a5370cedf3a/erdos-600/exterior-page-graph-and-degree-eight-insertion-obstruction.md). Every nonedge with common neighbors must have at least three; otherwise insert it. A root of degree d≥12 leaves at most m=9 exterior vertices, and the bound d(d−2)≤((m−2)/2) floor(m²/4) already rules it out. All degrees are even, so consider d=10 and pad the graph by isolates to order 22. The ten link vertices occur in five matched pairs and there are eleven exterior vertices.

Each link endpoint sees an even number of exterior contacts because its contacts are paired by its pages. It sees at least four, since each of the eight endpoints across the other link pairs must appear in at least two cross-pair witnesses, whereas one exterior contact supplies at most four. Opposite link ends have disjoint exterior neighborhoods. Thus each coordinate has endpoint counts (4,4) or (4,6) in some orientation; the eleven exterior places cannot support (4,8) or (6,6). Call counts 4 low and 6 high. Every contact of a low end is full (uses all five link pairs) and pairs any other specified cross contact exactly twice, by equality in the preceding count. Nonfull exposures have 0,3 or 4 contacts and use only high ends.

## A bound for the full words
Write F for the full word count and E for the number of full–full page edges. Full words are binary on the five link pairs. For a page edge they differ in four coordinates, and the common coordinate determines its page, at most once per vertex. Two vertices with identical words cannot share a full page neighbor (it would use the same marked coordinate twice). For two different words, a common full neighbor corresponds to two moves of weight four; their xor must be a two-coordinate mask and then there are only two orders for the moves. At each move there is at most one actual neighbor, even when word labels have multiplicity. Since the page graph is triangle-free, its full-induced graph therefore satisfies
```
Σ_x binom(deg_full(x),2) ≤ 2[binom(F,2)−E].
```
As in the [order-21 two-path argument](https://github.com/eliottcassidy2000/math/blob/c1139b556c0d187525fd9cae119ad92c084565a3/research/erdos600_same_order_gain_through_twenty_one_contact_matching_20261214.md), this counts actual marked landings, not distinct words. In particular F=8,E≥15 is impossible (Cauchy gives left side at least 2E²/8−E≥41.25, right side at most 26); F=10,E=25 is likewise impossible.

## The contact moments close the remaining cases
Let e be the number of high ends. If e≤4 a coordinate with two low ends forces F=8. The total contact count is 40+2e, so nonfull degrees sum to 2e. Hence E≥(40−2e)/2≥16, excluded above.

If e=5 label each high end 1. Every full word contributes in every coordinate, with four full zeros per coordinate; any two coordinates have full-word counts 00,01,10 each twice since those contain a low end. Thus 11 occurs F−6 times per coordinate pair. There are 5(10−F) contacts to nonfull vertices, each of degree at most four in the page graph, so 6≤F≤10. Sum the weights w of the full words and their two-bit counts to get
```
Σ w=5(F−4),       Σ binom(w,2)=10(F−6).
```
- F=6 permits no word of weight ≥2, but requires total weight 10.
- F=7 requires total weight 15 and pair-weight total 10. Thus Σ(w−1)(w−2)/2=2, permitting only weights 0,1,2,3, with exactly two words of weight 0 or 3. To reach total weight 15 both exceptional words must have weight 3; the remaining weights are 2,2,2,2,1. A weight-three word has two low coordinates. For a page at either low coordinate its partner must be full and complement all other bits, a weight-one word. The two coordinates require distinct actual partners. There is just one.
- F=8 has nonfull degree sum 10 and E≥15, impossible by the preceding bound.
- F=9 has nonfull degree sum 5, which cannot be made from the permitted degrees 3 and 4.
- F=10 has no positive-degree nonfull vertices, so E=25, impossible.

Hence every order-22 obstruction has maximum degree ≤8. No graph census is used here. The remaining order-22 task is the degree-eight contact chart on thirteen exterior places, not a new asymptotic conclusion.

The [concurrent complete order-22 proof](https://github.com/eliottcassidy2000/math/blob/d1e94324fc58d6428fc8630a81367a9372010b68/research/erdos600_same_order_gain_through_twenty_two_20261214.md) separately closes the degree-eight chart. The contact-moment calculation above is an independent census-free certificate for degree ten.

## Independent degree-eight chart, also at order 22

The full order-22 result now has an additional independent check, adapting the order-21 code with tighter local restrictions. At degree eight the exterior has thirteen vertices. Each coordinate has an even number of occurrences from 8 through 12 (each contact has degree 4 or 6). Thus the degree pairs, after orienting the uneven coordinates, are (4,4), (4,6), or (6,6). A degree-four contact has twelve required cross-pair appearances, exactly three per exterior neighbor; all four neighbors must be full. This forces every partial word to use high contacts only. After assigning all full words, all four words on a low contact must be paired with the complementary word off that coordinate. The code uses the presence of such partners as a necessary early test; the exact matching check still follows.

In each coordinate whose two target counts agree we may flip the bits independently so one full word has all such bits zero. Sorting with those free bits first makes the first full word obey that normalization. The other coordinates are already oriented by their target counts. This does not assume that full words are distinct. The support pruning is based on counting absent words in the union of two missing-coordinate sets, at most 13−8=5; equivalently the increment below uses `N−8`. The full–full edge lower bound and multiplicity-layer cube upper bound are unchanged.

The completed chart has 1,103 labeled support patterns in 107 coordinate-permutation classes after the indicated support filters, 491,978 word lists under this normalization passing pair/parity and the early low-contact check, 134 with individual matchings, and none with a triangle-free union. Their counts need not equal the other certificate's because the symmetry and prefilters differ. With degree ten excluded above and the established max-degree-six repair, this independently confirms the same-order edge gain at 22.

```js
const N=13,P=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const B=Array.from({length:16},(_,i)=>[0,1,2,3].filter(j=>i>>j&1));
const U=B.map((_,m)=>P.flatMap(([a,b],i)=>m&((1<<a)|(1<<b))?[i]:[]));
const perms=[];
function perm(X,Y){if(!Y.length)perms.push(X);
  else for(const y of Y)perm([...X,y],Y.filter(z=>z!==y));}
perm([],[0,1,2,3]);
const A=new Uint8Array(16),miss=new Uint8Array(4),un=new Uint8Array(6);
const shapes=new Map();
let labeled=0;
function supports(m,F,loss){
  if(m===16){
    if(miss.some(x=>(N-x)%2||N-x<8||N-x>12))return;
    const L=4*(N-F)-loss;
    if(F&&Math.ceil((4*F-L)/2)>Math.floor(F*Math.log2(F)/2))return;
    A[0]=F;labeled++;
    let key=null;
    for(const p of perms){
      const T=new Uint8Array(16);
      for(let i=0;i<16;i++)T[B[i].reduce((u,j)=>u|(1<<p[j]),0)]=A[i];
      const q=T.join(",");if(key===null||q<key)key=q;
    }
    if(!shapes.has(key))shapes.set(key,Array.from(A).reverse());
    return;
  }
  const max=Math.min(F,...U[m].map(i=>(N-8)-un[i]));
  for(let a=0;a<=max;a++){
    A[m]=a;
    if(a){for(const i of B[m])miss[i]++;for(const i of U[m])un[i]++;}
    supports(m+1,F-a,loss+a*B[m].length);
  }
  for(const i of B[m])miss[i]-=max;for(const i of U[m])un[i]-=max;
}
supports(1,N,0);
const counts=[0,0,0];
const low=X=>X&-X, index=x=>31-Math.clz32(x);
for(const M of shapes.values()){
  const masks=[];
  for(let m=15;m>=0;m--)for(let j=0;j<M[m];j++)masks.push(m);
  if(masks[0]!==15)throw Error("needs a full word");
  const target=[];
  for(let k=0;k<4;k++){const c=masks.filter(m=>m>>k&1).length;
     if(c===8)target.push(4,4);
     else if(c===10)target.push(4,6);
     else if(c===12)target.push(6,6);
     else throw Error("unreachable");
  }
  const force=target.reduce((m,t,i)=>!(i&1)&&t!==target[i+1]?m|(1<<(i>>1)):m,0);
  const rank=x=>16*(x&(15^force))+(x&force);
  const words=[],deg=new Uint8Array(8),cnt=new Uint8Array(24);
  const pairmask=P.map(([a,b])=>(1<<a)|(1<<b));
  const left=Array.from({length:N+1},()=>new Uint8Array(6));
  for(let i=N-1;i>=0;i--)for(let j=0;j<6;j++)
    left[i][j]=left[i+1][j]+Number((masks[i]&pairmask[j])===pairmask[j]);
  function pages(){
    const adj=Array(N).fill(0),links=Array(8).fill(0),moves=Array(N).fill(0);
    for(let i=0;i<N;i++)for(const k of B[masks[i]])links[2*k+(words[i]>>k&1)]|=1<<i;
    for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
      const x=masks[i]&masks[j]&~(words[i]^words[j]);
      if(x&&x===low(x)){moves[i]|=1<<j;moves[j]|=1<<i;}
    }
    const opts=[];
    for(const R of links){
      const r=[];
      function mat(X,path){
        if(!X){r.push(path);return;}
        const a=index(low(X));X^=1<<a;
        for(let Y=moves[a]&X;Y;Y&=Y-1){
          const y=low(Y);mat(X^y,[...path,[a,index(y)]]);
        }
      }
      mat(R,[]);if(!r.length)return;opts.push(r);
    }
    counts[1]++;opts.sort((a,b)=>a.length-b.length);
    function graph(k){
      if(k===8)return true;
      for(const e of opts[k]){
        let ok=true;const added=[];
        for(const [i,j] of e){
          if(adj[i]&adj[j]){ok=false;break;}
          adj[i]|=1<<j;adj[j]|=1<<i;added.push([i,j]);
        }
        if(ok&&graph(k+1))return true;
        for(const [i,j] of added){adj[i]^=1<<j;adj[j]^=1<<i;}
      }
      return false;
    }
    if(graph(0))counts[2]++;
  }
  function signs(i){
    if(i===N){if(!deg.some(x=>x%2)){counts[0]++;pages();}return;}
    const m=masks[i];
    if(m!==15&&masks[i-1]===15){
      for(let k=0;k<8;k++)if(target[k]===4){
        const coord=k>>1,bit=k&1;const S=words.filter(w=>(w>>coord&1)===bit);
        if(S.length!==4||S.some(w=>!S.includes(w^(15^(1<<coord)))))return;
      }
    }
    for(let x=0;x<16;x++){
      if((x&m)!==x||(i&&m===masks[i-1]&&(m===15?rank(x)<rank(words[i-1]):x<words[i-1])))continue;
      if(i===0&&(x&~force))continue;
      if(B[m].some(j=>{const u=2*j+(x>>j&1);return deg[u]>=target[u]||(m!==15&&target[u]===4);}))continue;
      const ix=[];
      for(let j=0;j<6;j++)if((m&pairmask[j])===pairmask[j]){
        const [a,b]=P[j],u=4*j+2*(x>>a&1)+(x>>b&1);
        cnt[u]++;ix.push(u);
      }
      let ok=true;
      for(let j=0;j<6;j++){
        let need=0;
        for(let k=0;k<4;k++)need+=Math.max(0,2-cnt[4*j+k]);
        if(need>left[i+1][j]){ok=false;break;}
      }
      if(ok){
        words.push(x);for(const j of B[m])deg[2*j+(x>>j&1)]++;
        signs(i+1);
        for(const j of B[m])deg[2*j+(x>>j&1)]--;words.pop();
      }
      for(const u of ix)cnt[u]--;
    }
  }
  signs(0);
}

if(labeled!==1103||shapes.size!==107||counts.join(",")!=="491978,134,0")
  throw Error(JSON.stringify({labeled,shapes:shapes.size,counts}));
```
