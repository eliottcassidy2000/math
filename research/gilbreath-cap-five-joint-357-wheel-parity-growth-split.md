# The joint 3·5·7 wheel splits the cap-five Gilbreath growth rate by width parity

Continue the [cap-five boundary fiber and its 3·5 wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/43e9404e50ca04b7dff302190f9409a6e078d6f4/abstract-concepts/gilbreath-cap-five-boundary-fiber-mod-three-wheel.md). With one translate required to pass all three odd wheels 3,5,7, the exact exponential bases are **sqrt(3)** on odd widths and **sqrt(2+sqrt(2))** on even widths. Upper bounds hold over all shifts, and explicit edge tapes realize matching lower bounds on every sufficiently large width of the indicated parity. These are counts of wheel-admissible raw tapes in this one fiber, not of prime runs.

## Why the faster interior is not available at odd widths

Use scaled residues coprime to 105. A step of raw half-gap height t after shift c adds c+t. After consuming the first even interior height, pair an odd height (1,3,5) with an even height (0,2,4). Each pair must pass both residues; parallel paths are counted separately. At the left edge the mandatory raw starts are [2,0] or [2,4] for odd width, and [3,1 or 5,0 or 2 or 4] for even width. From the right consume the mandatory [2,0 or 4] backward and allow one last odd step between the paired core and this right packet. Delete vertices which are not reachable from the left or cannot reach the right. This is still an upper bound, since first/last color changes are not enforced during this deletion.

On the odd-width live graph, the only maximal blocks are 2-by-2 matrices with row types (1,1),(2,2) or twice (1,2), and eigenvalue 3. They occur at c=49 and c=51; no two maximal blocks at one shift connect. The apparently faster c=50 component on residues 67,71,73 is accessible from the odd-width start but cannot exit to its prescribed right endpoint. The faster c=50 component on 82,86,88,92 is instead accessible and coaccessible at even widths. Its matrix is
```
1 1 0 0
1 2 1 0
0 1 2 1
0 0 1 1
```
with Perron root 2+sqrt(2), as seen from the positive eigenvector (1,1+sqrt(2),1+sqrt(2),1). The only other c=50 live block above three is on 37,41,43. Its rows (2,1,0),(1,2,1),(0,1,1) send (9,12,6) to at most (10/3) times that vector, below 2+sqrt(2). The exact integer replay certifies that all remaining blocks are strictly below 3 by a row-sum power test, and verifies that no two odd-width maximizers at the same shift connect. The resulting walk bounds are O(3^j) for j odd-width pairs and O((2+sqrt(2))^j) for j even-width pairs.

## Same boundary fiber, matching lower bounds

- Odd widths, c=49: from scaled residue 43 consume prefix (2,0,1,2,5,0) to reach 32. Take any j paired steps inside the block (32,34) returning to 32. Append the odd height 1 to arrive at 82, then suffix (0,1,2,5,2,3,4,2), ending at residue 73.
- Even widths, c=50: start at 29, take prefix (3,5,4,1,0) to reach 82. Take any j paired steps in the four-state block returning to 82. Append the odd height 5 to arrive at 32, then suffix (4,1,0,2), ending at residue 29.

Each endpoint has distance two to its neighbor. The two interior color strings as read outward from either end begin with 1 then first change to 3. Thus these are genuinely in the prescribed cap-five fiber, regardless of internal color changes. The blocks are primitive, and their return entries attain the stated exponential rates. Initial scaled residues are existential wheel certificates and arise from a single starting residue modulo 105.

## Exact replay

```js
const result=(()=>{

function wheel(P){
const gcd=(a,b)=>b?gcd(b,a%b):a;const S=Array.from({length:P},(_,i)=>i).filter(i=>gcd(i,P)===1), idx=new Map(S.map((r,i)=>[r,i]));
function graph(c){return S.map(x=>{let row=[];for(const a of [1,3,5]){const y=(x+c+a)%P;if(!idx.has(y))continue;for(const b of [0,2,4]){const z=idx.get((y+c+b)%P);if(z!==undefined)row.push(z)}}return row;});}
function scc(A){const inv=A.map(()=>[]);A.forEach((r,i)=>r.forEach(j=>inv[j].push(i)));const n=A.length,o=[], seen=new Set();function dfs(i){if(seen.has(i))return;seen.add(i);A[i].forEach(dfs);o.push(i);}for(let i=0;i<n;i++)dfs(i);seen.clear();function rev(i,b){if(seen.has(i))return;seen.add(i);b.push(i);inv[i].forEach(j=>rev(j,b));}let L=[];for(const i of o.reverse())if(!seen.has(i)){let b=[];rev(i,b);L.push(b.sort((a,b)=>a-b));}return L;}
return {S,graph,scc};}

const P=105,{S,graph,scc}=wheel(P),idx=new Map(S.map((x,i)=>[x,i]));
const starts=[[[2,0],[2,4]],[[3,1,0],[3,1,2],[3,1,4],[3,5,0],[3,5,2],[3,5,4]]];
function walk(c,x,ts,sign=1){for(const t of ts){x=(x+sign*(c+t)+P)%P;if(!idx.has(x))return -1;}return x;}
function closure(X,A){let Z=new Set(X);for(const i of Z)for(const j of A[i])Z.add(j);return Z;}
let maxPow=0,large=[[],[]],chains=[false,false];
for(let c=0;c<P;c++){
 const A=graph(c),Rev=A.map(()=>[]);A.forEach((row,i)=>row.forEach(j=>Rev[j].push(i)));
 const E=new Set(S.flatMap(x=>[walk(c,x,[2,0],-1),walk(c,x,[2,4],-1)]));
 const right=closure(S.map((x,i)=>[1,3,5].some(t=>E.has((x+c+t)%P))?i:-1).filter(i=>i>=0),Rev);
 for(let p=0;p<2;p++){
 const left=closure(S.flatMap(x=>starts[p].map(T=>walk(c,x,T))).filter(x=>x>=0).map(x=>idx.get(x)),A);
 const live=new Set([...left].filter(i=>right.has(i)));
 const W=A.map((r,i)=>live.has(i)?r.filter(j=>live.has(j)):[]);
 let winners=[];
 for(const B of scc(W)){
 const names=B.map(x=>S[x]), mat=B.map(i=>B.map(j=>W[i].filter(z=>z===j).length));
 if(p===1&&c===50&&String(names)==="82,86,88,92"){if(String(mat)!=="1,1,0,0,1,2,1,0,0,1,2,1,0,0,1,1")throw Error(mat);large[p].push([c,names]);winners.push(B);continue;}
 if(p===1&&c===50&&String(names)==="37,41,43"){if(String(mat)!=="2,1,0,1,2,1,0,1,1")throw Error(mat);continue;}
 if(String(mat)==="1,1,2,2"||String(mat)==="1,2,1,2"){large[p].push([c,names]);if(!p)winners.push(B);continue;}
 let v=B.map(()=>1n), pass=false;
 for(let t=1;t<=64;t++){v=mat.map(row=>row.reduce((a,m,j)=>a+BigInt(m)*v[j],0n));if(v.every(x=>x<3n**BigInt(t))){maxPow=Math.max(maxPow,t);pass=true;break;}}
 if(!pass)throw Error([c,p,names,mat]);
 }
 for(const B of winners)for(const C of winners)if(B!==C&&C.some(i=>closure(B,W).has(i)))chains[p]=true;
 }
}
return {maxPow, large, chains,
  odd:[walk(49,43,[2,0,1,2,5,0]),walk(49,32,[1]),walk(49,82,[0,1,2,5,2,3,4,2])],
  even:[walk(50,29,[3,5,4,1,0]),walk(50,82,[5]),walk(50,32,[4,1,0,2])]};

})();
if(String(result.chains)!=="false,false"||result.maxPow!==6||String(result.odd)!=="32,82,73"||String(result.even)!=="82,32,29")throw Error(result);
console.log(result);
```
