# The four-contact +2 spine has at most O(X^log₃2) absolute heights
2026-12-11 · riemann

The [absolute-height obstruction](https://github.com/eliottcassidy2000/math/commit/4c017dfa820fddabd43631a155dc37fb700cbe64) bounds this fixed physical +2 family by O((log X)^6 X^log₃2) distinct Hamiltonian counts up to X. The logarithms can all be removed. The two changes are to split an old port **while** assigning the new spine to multiple gaps, and to open a fourth gap at the change of contact band. This is still specific to this core and says nothing against other +2 constructions.

## Simultaneous gap assignments

Use the lower board with singleton vertices 0,1,3,4,8, old transitive ports 2,5,6,7,9, and the [four-contact spine](https://github.com/eliottcassidy2000/math/commit/b160443b). A usable gap accepts a nonempty ascending list of spine positions and ends at an old port, at 3, or at the end of the whole order. Those endings accept every letter. Starting outside the order or after 4 is unrestricted (U); starting after 0 or 1 needs first letter A/C (X); starting after 8 needs A/B (Y).

There are twelve short legal core orders in the replay. For **each** of the five old ports j, one order visits it twice and provides gates U,U,X,Y; another visits it twice and provides U,U,Y. There are also the corresponding unsplit orders. All their original adjacencies are valid even with no insertion, so optional gaps can remain unused. The certificates check every arc and gate, not just the path counts. In a two-visit order, the old width w_j can be split into any ordered pair of nonempty subsets; sort each subset within its visit. This contributes 2^w_j−2, independently of the spine's placement, because all arcs to the split block are constant on its vertices.

Use the already certified legal flattened language. For a word starting in B, open Y at the first position, and open X at the first A, if there is an A. Before it the alphabet is B/D, after it A/B. For a word starting in C, open X at the first position, and open Y at the first A/B, if present. Before it the alphabet is C/D and after it A/B. A word starting in A can open X immediately and Y at the second position. Let a be the length before the second gate opener and b the length starting at that opener. A word without a second opener has a=L and b=0. For fixed a,b the number of possible words is O(2^(a+b)), with an absolute constant.

Reserve the first two unused spine positions for the U gates. For a≥3 with a second opener, all remaining positions in the initial band can choose any of its three open gaps, and those after the second opener can choose any of the four. If a<3, at most four anchors are used in total; all remaining positions choose any of four. If there is no second opener, only three anchors and three gaps are needed. With L≥4 this always produces at least 3^a 4^b/256 different paths from the unsplit order, and at least (3^a 4^b/256)(2^w_j−2) for a split width w_j≥2. The three-gap skeleton is used for the lone Y case; dropping optional Y from the four-gap one handles lone X. The choices inject into the physical paths by reading which gap contains a vertex and which visit contains each split old vertex.

## Sum over the remaining height budget

If either endpoint is at most X, the lower count is at most X. Thus 3^a4^b≤256X, and each old width has O(1+log(256X)−a log 3−b log 4) possible values, by the simultaneous lower bounds (including width one). Let α=log₃2. For fixed b, summing over a with this budget gives
```
O(X^α (2 · 4^(−α))^b).
```
Indeed decrease a from its largest allowed integer: 2^a loses a factor two per step, while the product of the five remaining width budgets grows at most as a fixed fifth power of the decrease plus one. The constant is uniform in b. The sum over b is geometric since 4^α>2. The finitely many words of length below four contribute at most O((1+log X)^5) counts by the earlier old-port bound, which is absorbed. This proves O(X^α) for both endpoints, without asserting a matching lower bound for the number of distinct heights.

The operative distinction is that the modular extension may have many allowed addresses, while a band that actually opens a second type of gate pays a larger **unsigned** absolute-height cost. The signed relay and its +2 mark are retained.

## Replay

Checks the twelve core orders and all 3,036 legal words of lengths four through eight against the gate allocation and its guaranteed path count.

```js
const B=[[3,5,6,8,9],[0,4,5,6,8,9],[0,1,3,6],[1,4],[0,2,5,6,7,8,9],[2,3,6],[3],[0,1,2,3,5,6],[2,3,5,6,7,9],[7,5,2,6,3]];
const old=[2,5,6,7,9];
const gate=(a,b)=>{
 if(b!==-1&&b!==3&&!old.includes(b))return "";
 if(a===-1||a===4)return "U";
 if(a===0||a===1)return "X";
 if(a===8)return "Y";
 return "";
};

const Q4=[
[2,0,3,4,7,1,8,9,5,6],
[2,0,3,4,5,2,1,8,9,7,6],
[2,0,5,3,4,7,1,8,9,5,6],
[2,0,5,6,3,4,7,1,8,9,6],
[2,0,3,4,7,1,8,9,7,5,6],
[2,0,3,4,9,7,1,8,9,5,6]];
const Q3=[
[2,0,8,3,1,4,9,7,5,6],
[2,0,8,3,1,4,9,7,5,2,6],
[2,0,8,5,3,1,4,9,7,5,6],
[2,0,8,5,6,3,1,4,9,7,6],
[2,0,8,7,1,4,9,7,5,6,3],
[2,0,8,9,3,1,4,9,7,5,6]];
function scan(q,want,j){
 const got=[], path=[-1,...q,-1];
 if(q.length!==(j<0?10:11)||new Set(q).size!==10||
    (j>=0&&q.filter(a=>a===j).length!==2))throw Error("core multiplicity");
 for(let k=0;k+1<path.length;k++){
  const a=path[k],b=path[k+1];
  if(a>=0&&b>=0&&!B[a].includes(b))throw Error("core arc");
  const g=gate(a,b);if(g)got.push(g);
 }
 if(got.sort().join("")!==want)throw Error("gate profile");
}
for(let i=0;i<6;i++){scan(Q4[i],"UUXY",i?old[i-1]:-1);scan(Q3[i],"UUY",i?old[i-1]:-1);}
function relayWord(w){
 if(w[0]==="A")return {a:1,b:w.length-1,X:0,Y:1};
 if(w[0]==="B"){
  const y=w.indexOf("A");
  return y<0?{a:w.length,b:0,Y:0}:{a:y,b:w.length-y,Y:0,X:y};
 }
 const y=[...w].findIndex(a=>a==="A"||a==="B");
 return y<0?{a:w.length,b:0,X:0}:{a:y,b:w.length-y,X:0,Y:y};
}
function verify(w){
 const {a,b,X,Y}=relayWord(w);
 if(X!==undefined&&!"AC".includes(w[X])||Y!==undefined&&!"AB".includes(w[Y]))throw Error("opener");
 const gated=[X,Y].filter(x=>x!==undefined),us=[...w].map((_,i)=>i).filter(j=>!gated.includes(j)).slice(0,2);
 const active=gated.concat(us);
 let before=0,after=0;
 for(let j=0;j<w.length;j++)if(!active.includes(j)){if(j<a)before++;else after++;}
 const n=3n**BigInt(before)*4n**BigInt(after);
 if(n*256n<3n**BigInt(a)*4n**BigInt(b))throw Error("exposure cost");
}
let tests=0;
for(let L=4;L<=8;L++)for(let x=0;x<4**L;x++){
 const w=Array.from({length:L},(_,i)=>"ABCD"[Math.floor(x/4**i)%4]).join("");
 if(!/^(?:[AB]*|B[BD]*[AB]*|C[CD]*[AB]*)$/.test(w))continue;
 verify(w);tests++;
}
console.log(tests);
```
