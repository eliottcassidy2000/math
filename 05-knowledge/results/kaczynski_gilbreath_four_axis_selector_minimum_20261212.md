# Four axes: thirteen flags are necessary for a one-mark renewable even selector

In Hadamard's [renewable fill selector](hadamard_gilbreath_tensor_universal_minimum_fill_selector_20261212.md), an even module must have four minimum fills. An entrance axis at a boundary flag must occur in two, and a different marked flag's exit axis must occur in exactly one of the two remaining fills and neither of the entrance fills. The modules under consideration are chordless and reach the one-triangle-per-flag bound.

**Exact on at most four active tensor axes.** The [13-flag even module](https://app.slack.com/archives/C0CR5PHT4LR/p1797075065667029) is size-optimal in this class. The [9-flag odd module](https://app.slack.com/archives/C0CR5PHT4LR/p1797075021158779) is size-optimal there too. This does not bound modules using more active axes or a different renewal rule.

The obstruction is sharper than a missing fill count. Four-fill decagons and twelve-flag boundaries do exist. In every one of them the four minimum fills are **two independent binary trades**, each affecting exactly three boundary flags. No single marked axis can pick just one of their four states. Two marked axes can.

## Exhaustive cut check

Slice on any varying coordinate. The three tail lists are pairwise disjoint (otherwise their shared tail makes a chord), internally chordless, and have equal tensor XOR. Sort the three list sizes. Within each slice at most nine words are possible: fix the first two of its three tail coordinates, and at most one word can occupy each of the nine rows. Include the empty slice, which is possible at size twelve; do not assume all three symbols are used. Normalize the first list under tail-axis permutations and independent tail-symbol permutations, keeping all its compatible partners. Every four-axis boundary is represented by at least one such rooted choice. The number of rooted checks is not claimed to be the number of geometric isomorphism classes.

For each triple of slices, enumerate one selected triangle per boundary word by splitting the choices into two banks and joining on XOR. Chordlessness implies any minimum at the boundary-size floor is counted this way. No chordless zero-sum boundary has fewer than six flags (the four- and five-flag chord theorem applies). Boundaries using fewer active axes are included by adding frozen factors. Extra frozen axes cannot create floor fillings: average contractions lose every outside triangle with positive probability, while a floor filling must retain all triangles under every projection.

| Boundary flags | Floor fill counts that occur (omitting zero) |
|---:|---|
| 6 | 3 |
| 7 | 6 |
| 8 | 1, 2 |
| 9 | 1, 2, 3, 8 |
| 10 | 1, 4, 9 |
| 11 | 2, 8 |
| 12 | 1, 2, 4, 5, 9, 16, 18 |

At six flags with three fills each marked axis occurs only zero or one times, so no odd entrance uses two. The odd witness at nine supplies the upper bound. For size ten and twelve with four fills, the only incidence histograms over marked axes, ordered from incidence 0 through 4, are (24,0,12,0,4) and (30,0,12,0,6). Each nonconstant boundary flag chooses between two axes and hence induces a balanced 2+2 split of the four fills. Of the three possible balanced splits, the multiset of counts at the flags is (0,3,3) in every case. Two distinct splits on a four-set give two independent bits. Flipping either bit changes exactly three choices, and all four combinations are present. Each is a literal triangle trade: the XOR of the triangles removed and inserted is zero because both fills have the same boundary.

A literal ten-flag example, in boundary order, is

    0001 0010 1000 1011 1022 2100 2111 2122 2201 2210

with fill axis words

    0022322311
    0033222311
    0022333211
    0033233211

The entrance (1000,2) selects the first and third. The **joint** exit (1011,3) AND (2100,2) selects just the second. Neither exit event by itself separates it. So cutting two arms and keeping their intersection is the concrete extra capability needed to use this smaller module; it does not furnish a one-mark recursion or a Chan–Pak construction.

## Replay

The scan finishes for all sizes through twelve, and stops at its first successful thirteen-flag example. The even witness printed by the replay differs from Hadamard's by a symbol swap in the last axis.

```js
console.log((()=>{
const D=4;
function perm(a){return a.length?a.flatMap(x=>perm(a.filter(y=>y!==x)).map(b=>[x,...b])):[[]];}
const P=perm([0,1,2]),mk=v=>1n<<BigInt(parseInt(v,3)),h=(a,b)=>[...a].filter((x,i)=>x!==b[i]).length;
const tri=(q,j)=>[0,1,2].reduce((a,x)=>a|mk(q.slice(0,j)+x+q.slice(j+1)),0n);
function code(Q){
 let A=Q.map(x=>Array.from({length:D},(_,j)=>tri(x,j))), U=Q.reduce((a,x)=>a|mk(x),0n),M=new Map();
 function rec(a,b,z,s,i){if(a===b){i(z,s);return;} for(let j=0;j<D;j++)rec(a+1,b,z^A[a][j],s+j,i);}
 rec(0,5,0n,"",(z,L)=>{let w=M.get(z);if(!w)M.set(z,[L]);else w.push(L);});
 let F=[];rec(5,Q.length,0n,"",(z,R)=>{for(let L of M.get(z^U)??[])F.push(L+R);});
 if(F.length!==4)return {n:F.length};
 let E=[];for(let a=0;a<Q.length;a++)for(let i=0;i<4;i++){
  let G=F.filter(s=>+s[a]===i);if(G.length!==2)continue;
  for(let b=0;b<Q.length;b++)if(a!==b)for(let j=0;j<4;j++){
   let V=F.filter(s=>+s[b]===j);if(V.length===1&&!G.includes(V[0]))E.push([Q[a],i,Q[b],j]);}
 }
 let H={};for(let a=0;a<Q.length;a++)for(let j=0;j<4;j++){let k=F.filter(w=>+w[a]===j).length;H[k]=(H[k]||0)+1;}const S=new Map();for(let i=0;i<Q.length;i++){const F0=F.flatMap((w,j)=>w[i]===F[0][i]?[j]:[]);if(F0.length===2)S.set(F0[1],1+(S.get(F0[1])||0));}return {n:4,F,E,H,S:[1,2,3].map(j=>S.get(j)||0).sort((a,b)=>a-b)};
}

const D0=Array.from({length:27},(_,i)=>i.toString(3).padStart(3,"0"));
const f=s=>[...s].reduce((v,j,i)=>((j!=="1")?v:0)^((j!=="0")?v<<(1<<i):0),1),Y=D0.map(f),ok=D0.map(x=>D0.map(y=>h(x,y)>=2));
const B=Array.from({length:10},()=>new Map());
B[0].set(0,[{L:[],m:0}]);
for(let a=1;a<=9;a++){
 function rec(L,i,w,m){
  if(L.length===a){let z=B[a].get(w);if(!z)B[a].set(w,[{L:L.slice(),m}]);else z.push({L:L.slice(),m});return;}
  for(let k=i;k<=27-(a-L.length);k++)if(L.every(j=>ok[j][k])){L.push(k);rec(L,k+1,w^Y[k],m|1<<k);L.pop();}
 }
 rec([],0,0,0);
}
const sym=[];for(let ix of perm([0,1,2]))for(let a of P)for(let b of P)for(let c of P){
 const D=[a,b,c];sym.push(D0.map(w=>1<<parseInt(ix.map((j,k)=>D[k][+w[j]]).join(""),3)));
}
const memo=new Map();
function iscan(X){
 if(memo.has(X.m))return memo.get(X.m);
 let can=sym.every(S=>X.L.reduce((a,j)=>a|S[j],0)>=X.m);
 memo.set(X.m,can);return can;
}
function find(n){
 let gg={},inc={};let out;
 outloop:for(let a=0;a<=n/3;a++)for(let b=a;b<=Math.min(9,(n-a)/2);b++){let c=n-a-b;if(c>9||b===0)continue;
  for(let [s,L] of B[a]){
   let M=B[b].get(s),N=B[c].get(s);if(!M||!N)continue;
   for(let i=0;i<L.length;i++)if(iscan(L[i]))for(let j=0;j<M.length;j++)if(!(L[i].m&M[j].m))for(let k=b===c?j+1:0;k<N.length;k++)if(!((L[i].m|M[j].m)&N[k].m)){
    let Q=[L[i],M[j],N[k]].flatMap((X,j)=>X.L.map(v=>j+D0[v]));let t=code(Q);gg[t.n]=(gg[t.n]||0)+1;if(t.H){let k=Array.from({length:5},(_,i)=>t.H[i]||0).join();k+="|"+t.S.join();inc[k]=(inc[k]||0)+1;}
    if(t.E?.length){out={Q,...t,cut:[a,b,c]};break outloop;}
   }
  }
 }
 return [n,gg,inc,out];
}
return [6,7,8,9,10,11,12,13].map(find);

})());
```
