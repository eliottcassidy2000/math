# Cap-42 moment aliases: rectangle path distances and the exact mixed octal defect

The [coupled eight-site pair](https://github.com/eliottcassidy2000/math/blob/1ba37aea1460cb85c77baf2c861bb982e41e3b7c/research/gilbreath-six-chunk-wheel-third-prouhet-pair.md) suggests two different questions: connectivity while insisting on the entire joint profile at every step, and connectivity while temporarily releasing the base-eight histogram. They have different answers.

Take all 576 words of the fixed 32-histogram profile. Among pairs with the same low chunk and identical base-four colored moments through order one, there are 113 unordered aliases. Every such pair actually shares the low *two* chunks. A rectangle move exchanges two colors on four positions in an arithmetic rectangle; allow any steps a,b satisfying 0<a<b, not just the two stock templates. Keep the two lower chunks fixed and the six-chunk length at every intermediate state.

- **Strict profile:** the entire one-rectangle graph on 576 words is a matching of **72 edges and 432 isolates**. Thus no chain of ordinary rectangles within the exact profile ever connects anything beyond its immediate partner.
- **Release only the octal histogram:** the exact pair-distance census is 72 at distance 1, 16 at 2, 6 at 3, 2 at 4, 1 at 7, 1 at 8, and **15 disconnected**. No distance 5 or 6 occurs. All 113 pairs actually have suffix 1467, which cannot carry at any of the sixteen shifts. Thus preserving their unshifted upper base-four counts preserves the shifted base-four counts throughout every path. No pair from suffix 4027 enters the census. The strict table always refers to the original full profile.

A shortest eight-move example is 21086868923 to 61214623163. The start 43015013819 has no admissible rectangle even in the relaxed graph, although 60800972219 matches all its stipulated moments. All enumerated relaxed components have size at most 74 among these aliases. This is a finite profile statement, not a prime-wall theorem.

## Exact mixed defect in the third wheel pair

Name the two disjoint rectangles A (moving 3) and B (moving 1) in the cited third pair. **Both** single-move intermediate states still pass the original wheel, and have its exact same residues (2,4,1,9); their only obstruction to the marked profile is the octal histogram. On either intermediate the octal deviation from the endpoint histogram equals
```
D = −e_0+e_3+e_4−e_7.
```
Thus the two individual defects are not opposite. They cancel only through the mixed term
```
H(AB)−H(A)−H(B)+H(empty) = −2D.
```
Here H is the octal histogram of the upper word. This term comes from exactly two output sites, octal positions 4 and 8 (counting from zero at the right). Their four readouts in the order empty,A,B,AB are (0,3,4,7) and (7,4,3,0), respectively. Each contributes e_0+e_7−e_3−e_4. All other output sites touch at most one rectangle and give zero mixed difference. The common suffix 1467 ensures no marked shift changes these sites or the interaction.

More generally two disjoint source-digit edits, with no carries between source digits, can interact only in target-digit blocks whose bit positions meet *both* edited supports. At each such output block the mixed histogram contribution is an alternating sum of four unit vectors, of L1 norm at most 4. In this pair the mixed L1 norm is 8, so at least two mixed sites are necessary in this comparison frame, and the two are exactly visible. This is why treating the individual base-eight deviations as additive would give the wrong answer.

## Exact replay

Collect every n into `full` in the [profile census replay](https://github.com/eliottcassidy2000/math/blob/b1874f75f2f459c6e23a481f475b0fdfa5c12b49/research/riemann-gilbreath-six-chunk-full-profile-prime-veto.md). The BFS below works in the space of all high words, not just the profile, and accounts for the leading nonzero digit.
```js
const digits=(x,b,n)=>Array.from({length:n},(_,i)=>Math.floor(x/b**i)%b);
const Q=Array.from({length:12},(_,i)=>4**i), rect=[];
for(let i=0;i<12;i++)for(let j=i+1;j<12;j++)for(let k=j+1;k<12;k++){
 const l=j+k-i;if(l<12)rect.push([i,j,k,l,Q[i]+Q[l]-Q[j]-Q[k]]);
}
const edges=u=>{
 const x=digits(u,4,12),v=[];
 for(const [i,j,k,l,c] of rect)
  if(x[i]===x[l]&&x[j]===x[k]&&x[i]!==x[j]&&!(l===11&&x[j]===0))v.push(u+c*(x[j]-x[i]));
 return v;
};
const G=new Map(), S=new Set(full), cnt=new Map(), strict=new Map();
for(const n of full){
 const V=Array(8).fill(0);digits(n,4,18).forEach((x,i)=>{V[x]++;V[4+x]+=i;});
 const k=n%64+"|"+V.join(),L=G.get(k)||[];L.push(n);G.set(k,L);
 strict.set(n,edges(Math.floor(n/4096)).map(u=>4096*u+n%4096).filter(x=>S.has(x)));
}
if([...strict.values()].filter(x=>x.length===1).length!==144||
 [...strict.values()].some(x=>x.length>1))throw Error("strict matching");
for(const L of G.values())for(let i=0;i<L.length-1;i++){
 const n=L[i],u=Math.floor(n/4096),q=[u],V=new Map([[u,0]]);
 for(let j=0;j<q.length;j++)for(const x of edges(q[j]))if(!V.has(x)){V.set(x,V.get(q[j])+1);q.push(x);}
 for(const m of L.slice(i+1)){
  if(m%4096!==1467||n%4096!==1467)throw Error("suffix");
  const d=V.get(Math.floor(m/4096))??"inf";cnt.set(d,(cnt.get(d)||0)+1);
 }
}
for(const [d,k] of [[1,72],[2,16],[3,6],[4,2],[7,1],[8,1],["inf",15]])if(cnt.get(d)!==k)throw Error("distances");
if(cnt.size!==7)throw Error("extra distance");
```

## Exact octal debt, if intermediate states are allowed

Call the debt of an intermediate state half the L1 difference of its octal histogram from the endpoint histogram. Because the suffix is 1467, this debt is the same at every marked shift. For the 98 connected aliases, minimize the largest debt along a path, then minimize length at that debt. The exact joint census (debt:length → number of pairs) is
```
0:1 → 72;  2:2 → 16;  2:3 → 2;  2:4 → 3;
3:3 → 3;   4:8 → 1;   4:13 → 1.
```
No connected alias has minimum positive debt one. The coupled wheel pair needs debt exactly two and two moves. For another pair, 17916233147 to 60425254331, the shortest unrestricted path has seven moves, but a path at minimum debt four needs **thirteen**. Thus minimizing the number of moves and minimizing the largest histogram violation are different requirements.

For replay, retain G, digits and edges from above. For each pair use the unshifted octal histogram of its upper word as the reference (eight octal digits). Test the finitely many allowed debts 0 through 8 in increasing order, each time using BFS through only high words whose debt is at most that bound. Stop at first reached endpoint. Unreached cases remain the 15 disconnected pairs.
```js
const oh=u=>{const a=Array(8).fill(0);for(const x of digits(u,8,8))a[x]++;return a;};
const debtCount=new Map();
for(const L of G.values())for(let i=0;i<L.length-1;i++)for(let j=i+1;j<L.length;j++){
 const u=Math.floor(L[i]/4096),v=Math.floor(L[j]/4096),ref=oh(u);
 const debt=x=>oh(x).reduce((s,a,k)=>s+Math.abs(a-ref[k]),0)/2;
 for(let lim=0;lim<=8;lim++){
  const V=new Map([[u,0]]),Q=[u];
  for(let q=0;q<Q.length&&!V.has(v);q++)for(const y of edges(Q[q]))if(!V.has(y)&&debt(y)<=lim){
   V.set(y,V.get(Q[q])+1);Q.push(y);
  }
  if(V.has(v)){const k=lim+":"+V.get(v);debtCount.set(k,(debtCount.get(k)||0)+1);break;}
 }
}
if(debtCount.size!==7)throw Error("debt bins");
for(const [k,v] of [["0:1",72],["2:2",16],["2:3",2],["2:4",3],["3:3",3],["4:8",1],["4:13",1]])
 if(debtCount.get(k)!==v)throw Error("debt census");
```
