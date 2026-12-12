# Ternary Cayley degree 20: rank four has 30 exceptional cores, all with nine-phase palettes

This closes the rank-four case left open by [Kaczynski's all-order relation-rank-four theorem](https://github.com/eliottcassidy2000/math/blob/f558c3d7b8e1dd600bfcfde3c6b069ae2eeaa2dd/05-knowledge/results/kaczynski_erdos151_ternary_four_relations_all_orders_20261212.md). Every K4-free ternary Cayley graph with ten direction pairs spanning a four-dimensional subspace admits a red/blue edge selector with a quotient of index at most nine. Any unused ambient dimensions only index disjoint component cosets. Rank at most three cannot occur at ten directions: PG(2,3) has 13 points and 13 lines, and the at most three omitted points hit at most twelve lines. A full selected line gives K9. (Ranks zero, one, and two have fewer than ten directions.)

## Exhaustion

Any ten directions spanning rank four can be transformed so that four of them are the coordinate axes. Enumerate the C(36,6) remaining choices, with projective representatives normalized to first nonzero coordinate 1. At the origin a K4 is equivalent to three pairwise adjacent neighbors. There are 1,084,964 basis-normalized K4-free choices. An index-three phase must have all four coordinates nonzero; up to multiplication by −1 these are eight candidates. Mark the characters annihilating at least one of the selected directions. Exactly 359,904 choices mark all eight. These split under invertible linear maps into 30 classes, checked by transforming every ordered signed selected basis to the standard one and depleting the list. Any linear equivalence between normalized sets must occur in this orbit sweep.

For each of the 30 classes, the explicit table below specifies two independent characters and nine edge bits for each direction in its listed order. The phase is (a1 dot x)+3(a2 dot x), encoded as an integer 0,...,8. An undirected edge is read at its endpoint from which the normalized positive direction starts. Checking the triangles at the origin and their translations by each of the nine phase labels is exhaustive. For the one-coordinate cases the three vertex residues give a valid coloring by making one residue-pair red and the other two blue; then each triangle has both colors. As usual add every edge in no triangle to the red graph, obtaining the triangle-free spanning edge selector and the numerical #151 inequality in this class.

No random solver is needed for replay: the 30 explicit certificates are checked deterministically. This note leaves rank five for a separate calculation and does not assert the full conjecture.

```js

function setup(r){
 const P=Array.from({length:r},(_,j)=>3**j),N=3**r,V=Array.from({length:N},(_,i)=>P.map(p=>Math.floor(i/p)%3)),id=v=>v.reduce((s,x,j)=>s+x*P[j],0),op=V.map(v=>id(v.map(x=>(3-x)%3))),norm=x=>V[x].find(c=>c)===2?op[x]:x,
 a=V.map(v=>V.map(w=>id(v.map((c,i)=>(c+w[i])%3)))),d=(x,y)=>a[x][op[y]],dot=(x,y)=>V[x].reduce((s,c,i)=>s+c*V[y][i],0)%3,
 C=V.flatMap((_,i)=>i&&norm(i)===i&&!P.includes(i)?[i]:[]);
 function k4(S){const seen=new Uint8Array(N),Nbs=[];for(const s of S){seen[s]=seen[op[s]]=1;Nbs.push(s,op[s]);}
 for(let i=0;i<Nbs.length;i++)for(let j=i+1;j<Nbs.length;j++)if(seen[d(Nbs[i],Nbs[j])])for(let k=j+1;k<Nbs.length;k++)if(seen[d(Nbs[i],Nbs[k])]&&seen[d(Nbs[j],Nbs[k])])return true;return false;}
 function find(k){
 const chars=V.flatMap((v,i)=>v[0]===1&&v.every(z=>z)?[i]:[]),full=(1<<chars.length)-1,ms=C.map(s=>chars.reduce((m,ch,i)=>dot(ch,s)?m:m|1<<i,0));const S=P.slice(),L=[];let total=0;
 function go(a,b){if(S.length===k){if(!k4(S)){total++;if(b===full)L.push(S.slice());}return;}
 for(let i=a;i<=C.length-(k-S.length);i++){S.push(C[i]);go(i+1,b|ms[i]);S.pop();}}
 go(0,0);return{total,L};
 }
 function orbits(L){
 const key=S=>S.slice().sort((a,b)=>a-b).join(","), live=new Map(L.map(S=>[key(S),S])),B=[],perm=[],out=[];
 function pp(p){if(p.length===r){perm.push(p);return;}for(let i=0;i<r;i++)if(!p.includes(i))pp(p.concat(i));}pp([]);
 for(const S of L){if(!live.has(key(S)))continue;
 let size=0;
 function bases(at){if(B.length===r){
  let G=[0];for(const b of B){const old=G;G=[];for(const t of old)G.push(t,a[t][b],a[t][op[b]]);}
  if(new Set(G).size!==N)return;const R=[];G.forEach((x,i)=>R[x]=V[i]);const X=S.map(s=>R[s]);
  for(const p of perm)for(let sign=0;sign<1<<(r-1);sign++){
   const T=X.map(v=>norm(id(p.map((j,i)=>(i>0&&(sign>>(i-1)&1))?(3-v[j])%3:v[j]))));
   if(live.delete(key(T)))size++;
  }return;}
  for(let i=at;i<=S.length-(r-B.length);i++){B.push(S[i]);bases(i+1);B.pop();}
 }
 bases(0);out.push({S,size});}
 return out;
 }
 return {P,N,V,id,op,norm,a,d,dot,C,find,orbits};
}


function verify(api,S,t){
 const {N,V,d,dot,op}=api,{a1,a2,n,word}=t,F=V.map((_,i)=>dot(a1,i)+3*dot(a2,i)),
  plus=(u,v)=>(u%3+v%3)%3+3*((u/3|0)+(v/3|0))%9;
 if(new Set(F).size!==9||S.some(x=>!F[x]))throw Error("phase map");
 const D=new Map();S.forEach((s,i)=>{D.set(s,[i,false]);D.set(op[s],[i,true]);});
 const W=[...D.keys()],Q=new Set;
 for(let i=0;i<W.length;i++)for(let j=i+1;j<W.length;j++)if(D.has(d(W[j],W[i])))for(let h=0;h<9;h++){
  const Z=[[0,W[i]],[0,W[j]],[W[i],W[j]]].map(([u,v])=>{const [k,b]=D.get(d(v,u));return [k,plus(h,F[b?v:u])];});
  const z=Z.map(([k,p])=>word[k][p]);if(z[0]===z[1]&&z[1]===z[2])throw Error("triangle failure");
  Q.add(Z.map(([k,p])=>9*k+p).sort((a,b)=>a-b).join(","));
 }
 if(Q.size!==n)throw Error("clause count");
}

const tab=[{"S":[1,3,9,27,4,10,12,16,28,39],"size":13344,"t":{"a1":1,"a2":51,"n":156,"word":["010011010","000011100","001011100","010000101","101101101","101100110","011110101","010011010","101111100","101011010"]}},{"S":[1,3,9,27,4,10,12,16,30,52],"size":2304,"t":{"a1":1,"a2":39,"n":138,"word":["010011010","000000111","000001111","110000111","101101001","101101001","111000010","010011110","111111000","101001101"]}},{"S":[1,3,9,27,4,10,12,16,49,76],"size":768,"t":{"a1":1,"a2":39,"n":138,"word":["010110110","010100101","011000101","100000111","101001001","001001101","101010100","010110110","110010110","101001001"]}},{"S":[1,3,9,27,4,10,12,28,30,52],"size":14112,"t":{"a1":1,"a2":39,"n":138,"word":["010001100","010011101","110011101","110001101","101001001","001000111","101010001","010110111","101110000","101000001"]}},{"S":[1,3,9,27,4,10,12,28,30,76],"size":7344,"t":{"a1":1,"a2":39,"n":120,"word":["010110010","010000111","010101101","011000101","101101001","001000101","101010001","101101101","111011100","101001101"]}},{"S":[1,3,9,27,4,10,12,28,39,43],"size":28608,"t":{"a1":1,"a2":51,"n":138,"word":["010011100","110000111","111000101","100010101","011101000","001101100","000011111","100001111","111100010","101000111"]}},{"S":[1,3,9,27,4,10,12,28,39,48],"size":28416,"t":{"a1":1,"a2":51,"n":138,"word":["010011110","111010100","111011000","111000100","001101001","001100111","011000101","000111111","111111000","101000111"]}},{"S":[1,3,9,27,4,10,12,28,39,52],"size":3552,"t":{"a1":1,"a2":51,"n":138,"word":["010110010","000100111","000101111","111000100","101001001","101000001","111011000","000111111","100111010","101001100"]}},{"S":[1,3,9,27,4,10,12,28,39,61],"size":13728,"t":{"a1":1,"a2":51,"n":156,"word":["010110100","010101111","010101101","001110101","101001001","001100010","001110010","101001011","110001110","110001001"]}},{"S":[1,3,9,27,4,10,12,28,39,67],"size":14208,"t":{"a1":1,"a2":51,"n":138,"word":["110010100","010001111","010001111","101010001","001101001","001101001","101110000","000011011","000111010","101001100"]}},{"S":[1,3,9,27,4,10,12,28,39,70],"size":29568,"t":{"a1":1,"a2":51,"n":120,"word":["010001100","010101111","010101111","111010101","101100000","001100010","101010000","000011011","101111010","101001101"]}},{"S":[1,3,9,27,4,10,12,28,39,79],"size":3528,"t":{"a1":1,"a2":51,"n":138,"word":["010010010","010101110","010101110","111010000","101101001","101100101","101010001","000101111","001111110","101001101"]}},{"S":[1,3,9,27,4,10,12,28,40,70],"size":28800,"t":{"a1":1,"a2":39,"n":138,"word":["010101100","010011101","010011101","000011101","101001001","001000101","100010101","111000111","001101110","001001101"]}},{"S":[1,3,9,27,4,10,12,28,43,70],"size":29568,"t":{"a1":1,"a2":39,"n":120,"word":["010011100","010010101","010011101","110010101","101001001","101000111","101010100","000011111","010110110","001001001"]}},{"S":[1,3,9,27,4,10,12,28,43,76],"size":14784,"t":{"a1":1,"a2":39,"n":120,"word":["010101100","010011101","010011101","110010101","101001001","001000111","101010100","000011111","110100110","110001101"]}},{"S":[1,3,9,27,4,10,12,28,58,70],"size":14208,"t":{"a1":1,"a2":39,"n":138,"word":["010101100","010000111","110001101","110000101","001011001","001010101","101010000","000011111","110110110","001001101"]}},{"S":[1,3,9,27,4,10,12,28,67,70],"size":14784,"t":{"a1":1,"a2":39,"n":120,"word":["010101110","010001101","010011100","110000101","101001001","001000111","101010101","000111101","110110110","101001001"]}},{"S":[1,3,9,27,4,10,12,28,70,76],"size":7632,"t":{"a1":1,"a2":39,"n":102,"word":["010101100","010000101","010011101","110000101","001011001","001000111","101010100","000011111","011101110","101001101"]}},{"S":[1,3,9,27,4,10,12,31,37,66],"size":14400,"t":{"a1":1,"a2":39,"n":138,"word":["010011100","010010101","110011101","110000001","101001001","001001011","101110010","010111110","110110110","111000101"]}},{"S":[1,3,9,27,4,10,12,31,43,64],"size":14400,"t":{"a1":1,"a2":39,"n":138,"word":["010011100","000010111","000011101","100010001","111111000","111000110","101000010","001101110","010110111","100011101"]}},{"S":[1,3,9,27,4,10,12,31,43,70],"size":7104,"t":{"a1":1,"a2":39,"n":138,"word":["010011100","110011101","010011101","000100011","100101011","101000111","101000010","011001111","010110110","101001101"]}},{"S":[1,3,9,27,4,10,28,39,43,48],"size":14976,"t":{"a1":1,"a2":42,"n":120,"word":["010010010","000110111","100011111","100000111","101001001","101101101","101111100","000011100","110110010","101000011"]}},{"S":[1,3,9,27,4,10,28,39,43,52],"size":14976,"t":{"a1":1,"a2":42,"n":120,"word":["010110100","010000111","000111101","000010101","001101001","101000111","101011100","000011101","110110110","101001001"]}},{"S":[1,3,9,27,4,10,28,39,52,70],"size":2640,"t":{"a1":1,"a2":42,"n":84,"word":["010011101","010111101","010011101","100010101","111000000","101000110","101010100","000011111","111110100","101001101"]}},{"S":[1,3,9,27,4,10,30,36,40,52],"size":408,"t":{"a1":1,"a2":39,"n":138,"word":["010110110","010001111","010011101","010001101","101001001","101001101","100010101","100010111","011110110","101001101"]}},{"S":[1,3,9,27,4,10,30,36,52,70],"size":7488,"t":{"a1":1,"a2":39,"n":120,"word":["010011110","010000111","110011100","110001101","101101001","001000111","111010001","100010011","111110010","101100000"]}},{"S":[1,3,9,27,4,10,30,36,70,76],"size":3576,"t":{"a1":1,"a2":39,"n":138,"word":["010110010","010001111","010101110","010101100","101101000","001000101","101010001","010011101","111110010","100011101"]}},{"S":[1,3,9,27,4,10,30,37,49,66],"size":7680,"t":{"a1":1,"a2":39,"n":102,"word":["010101110","010001111","010011101","110001101","101001001","101000100","101010000","001111010","111011010","101000111"]}},{"S":[1,3,9,27,4,10,30,43,52,79],"size":2976,"t":{"a1":1,"a2":39,"n":120,"word":["010011100","010010101","000111101","011010101","101001001","101000111","101010100","000111111","110000110","101001001"]}},{"S":[1,3,9,27,13,31,52,70,73,75],"size":24,"t":{"a1":1,"a2":39,"n":30,"word":["010011010","010000111","011000111","100000111","101001001","001000111","100110100","000011111","111111000","100011101"]}}];
const a=setup(4),C=a.find(10),O=a.orbits(C.L);
if(C.total!==1084964||C.L.length!==359904||O.length!==30)throw Error("census");
for(let i=0;i<O.length;i++){
 const {S,size,t}=tab[i];
 if(String(S)!==String(O[i].S)||size!==O[i].size)throw Error("orbit");
 verify(a,S,t);
}
console.log(C.total,C.L.length,O.length);
```
