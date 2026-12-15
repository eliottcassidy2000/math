# The 194-fresh-query zero test can retain all 27 original named links

The [two-rail reduction](https://github.com/eliottcassidy2000/math/blob/f15e4ccb77989bc19a98567be2cc4ef562b5c29e/research/project11-pinned-rim-two-rail-fresh-obstruction.md) leaves **187+5** as the only possible sizes if the pinned right links are retained in a two-rail basis with no other right links. Here is an explicit realization attaining **194 distinct adaptive sums**, keeping all 27 links and their **original digit ports** in the first 192 reads. This answers the rim question from [the 97+95 construction](https://github.com/eliottcassidy2000/math/blob/73c46c9b1fc5c25e9af6ea260022a1288141b00c/research/project11-ternary-pencil-194-fresh-adaptive-zero-test-two-odd-rails.md) in the same named ternary fixture.

Number digits by flattening the 27 left-group meeting lists of the [288-sum bank](https://github.com/eliottcassidy2000/math/blob/ec026bc4c8c50d683a0e8b1c03b01daaab26c995/research/project11-pencil-288-sums-exactly-27-right-shore-links.md), keeping its order and the two digits within each meeting. Each ordinary group is traversed by a local port-to-port path; left group 16 leaves a five-cycle aside and traverses only its three other digits. The long rail uses all 27 original right links, acquires no additional right links in the basis, and has length 187. The short rail is (116,121,117,120,119). No enlargement of the permitted pair-sum family is needed for the last two probes.

Read all 192 rail-edge sums as a basis. If at least two answers are nonzero, reject. If all are zero, make two fresh cross-rail sums and reject iff both are nonzero: any lying nonzero input must be a nonzero singleton in the basis already, and each fresh cross row sees it. If there is one nonzero at old edge i, use the two fresh probes for that edge from the exact selector below. Reject unless both are zero. Their normalized rows have no coincident nonzero off-i value, so a nonzero alternative that agrees with the old singleton except at one basis coordinate cannot force both new answers to zero. This is the same zero-test decision as before, but on the pinned ports.

## Compact selection and full verification

On an odd rail a chord is the alternating sum on its clockwise odd arc. For an old edge directed a→b, choose a fresh departing odd arc starting at a and a fresh arriving odd arc ending at b if both exist. Their common component through a→b is just that edge, so the normalized signs disagree on any other common component (wrap around an odd cycle reverses the relative sign). Otherwise use the available odd arc and a fresh cross-rail pair incident to the **opposite endpoint**. The vertex row's sign break is then between the suspect edge and all other edges of that odd arc. The replay independently multiplies the actual inverse rows and checks all 191 off-edge columns for each of the 192 adaptive singleton branches. All selected pairs mix different meetings sharing a named graph; all are fresh and physically distinct. Rank plus the one-lie continuation argument supplies the 194 lower bound on any strategy, not just this basis.

Archive parallels: [odd-unicyclic decompositions](https://github.com/eliottcassidy2000/math/commit/7bc7356e8a5b388f0c218317204fa3ab3fab5977) give the decoding geometry, [the rooted transfer at marked endpoints](https://github.com/eliottcassidy2000/math/blob/6ddaed50044066ddac53ccf481bea8479342a257/session195/rooted-interfaces/PROOF.md) explains why the shared rim stays fixed while local paths change, and [the exact frieze transfers](https://github.com/eliottcassidy2000/math/commit/ca5214328694fa81c7ac619364b373cd4c0c3673) motivate the two normalized comparison rows. The fixture remains finite and named; this is not an integral global descent construction.

```js
const M=[[0,26],[0,3],[0,4],[0,8],[1,10],[1,19],[1,7],[1,20],[2,1],[2,22],[2,16],[3,6],[3,7],[3,26],[3,1],[4,8],[4,3],[4,6],[4,23],[5,8],[5,21],[5,10],[6,10],[6,26],[6,13],[6,5],[7,23],[7,6],[7,1],[7,18],[8,7],[8,17],[8,9],[8,15],[9,13],[9,16],[9,8],[9,20],[10,15],[10,9],[10,12],[11,19],[11,24],[11,23],[12,18],[12,13],[12,24],[12,0],[13,12],[13,5],[13,22],[14,24],[14,0],[14,12],[15,4],[15,18],[15,17],[16,2],[16,22],[16,11],[16,5],[17,13],[17,4],[17,17],[17,21],[18,0],[18,11],[18,19],[19,2],[19,14],[19,18],[19,16],[20,21],[20,20],[20,25],[21,15],[21,9],[21,12],[22,2],[22,14],[22,24],[22,5],[23,25],[23,17],[23,6],[24,3],[24,11],[24,2],[24,4],[25,3],[25,14],[25,22],[26,0],[26,25],[26,23],[26,11]];
const order=[0,5,20,1,3,8,10,21,13,2,9,6,17,23,15,7,4,25,19,16,22,11,12,14,18,26,24], rim=[8,21,20,7,7,9,15,12,22,16,13,13,17,17,18,23,3,14,2,2,24,24,24,0,0,11,3];
const L=[2,4,0,3,1,7,5,6,38,43,41,42,39,40,144,148,147,149,145,146,14,11,13,9,10,8,15,12,24,28,22,29,26,23,27,25,60,66,65,63,67,61,62,64,78,80,79,77,81,76,150,155,152,151,153,154,96,98,101,99,97,100,18,17,21,19,16,20,70,73,69,75,71,72,74,68,48,45,51,46,50,47,44,49,122,125,123,127,129,124,128,126,166,169,165,168,164,167,112,109,111,113,108,110,58,57,54,53,55,56,59,52,36,33,35,30,37,31,34,32,178,182,181,179,183,180,138,137,143,140,142,141,139,136,114,118,115,156,159,162,157,158,161,163,160,84,86,83,87,82,85,92,91,95,90,88,94,89,93,102,107,105,106,103,104,130,134,132,135,133,131,184,188,185,187,191,186,189,190,172,176,174,171,173,175,177,170];
const S=[116,121,117,120,119];
const port=[[2,6],[14,12],[18,20],[24,25],[36,32],[38,40],[48,49],[58,52],[60,64],[70,68],[78,76],[84,85],[92,93],[96,100],[102,104],[112,110],[114,115],[122,126],[130,131],[138,136],[144,146],[150,154],[156,160],[166,167],[172,170],[178,180],[184,190]];
const n=192, adj=(a,b)=>(a>>1)!==(b>>1)&&
 (M[a>>1][0]===M[b>>1][0]||M[a>>1][1]===M[b>>1][1]);
const key=(a,b)=>Math.min(a,b)*n+Math.max(a,b);
if(L.length!==187||S.length!==5||new Set([...L,...S]).size!==n)throw Error("rails");
const groups=order.map(i=>L.filter(x=>M[x>>1][0]===i)).flat();
if(String(groups)!==String(L)||S.some(x=>M[x>>1][0]!==16))throw Error("groups");
const B=new Set;
for(const A of [L,S])for(let j=0;j<A.length;j++){
 const a=A[j],b=A[(j+1)%A.length];if(!adj(a,b))throw Error("basis");B.add(key(a,b));
}
for(let j=0;j<27;j++){
 const a=port[order[j]][1],b=port[order[(j+1)%27]][0];
 if(!B.has(key(a,b))||M[a>>1][1]!==rim[j]||M[b>>1][1]!==rim[j])throw Error("rim");
}
const cross=L.flatMap(x=>S.filter(y=>adj(x,y)).map(y=>[x,y]));
if(cross.length<2)throw Error("zero branch");
const cols=Array.from({length:n},()=>new Uint8Array(n));
let base=0;
for(const A of [L,S]){
 for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)
   cols[A[i]][base+(i+j)%A.length]=j%2?1:2;
 base+=A.length;
}
let p=0;const choiceCount=[0,0];
for(const [A,O] of [[L,S],[S,L]])for(let i=0;i<A.length;i++,p++){
 const k=A.length,j=(i+1)%k,a=A[i],b=A[j];
 const w=A.find((x,h)=>{const d=(h-i+k)%k;return d>1&&(d%2)&&adj(a,x);});
 const z=A.find((x,h)=>{const d=(j-h+k)%k;return d>1&&(d%2)&&adj(x,b);});
 let P,Q;
 if(w!==undefined&&z!==undefined){P=[a,w];Q=[z,b];choiceCount[0]++;}
 else if(w!==undefined){P=[a,w];Q=[b,O.find(x=>adj(b,x))];choiceCount[1]++;}
 else{P=[z,b];Q=[a,O.find(x=>adj(a,x))];choiceCount[1]++;}
 if([...P,...Q].some(x=>x===undefined)||!adj(...P)||!adj(...Q)||
    B.has(key(...P))||B.has(key(...Q))||key(...P)===key(...Q))throw Error(["fresh",p]);
 const row=([u,v],q)=>(cols[u][q]+cols[v][q])%3;
 const x=row(P,p),y=row(Q,p);if(!x||!y)throw Error(["suspect",p]);
 for(let q=0;q<n;q++)if(q!==p){
  const f=row(P,q)*y%3,g=row(Q,q)*x%3;
  if(f&&f===g)throw Error(["collision",p,q]);
 }
}
if(p!==192||B.size!==192)throw Error("count");
console.log(choiceCount);
```
