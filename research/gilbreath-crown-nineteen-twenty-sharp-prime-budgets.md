# Exact robust crown budgets for nineteen and twenty matched pairs

In the [same disjoint-tile compiler as the fifteen-through-eighteen result](https://github.com/eliottcassidy2000/math/blob/32fdc907bae51d0907f18702e948ec450ce571b1/research/gilbreath-crown-fifteen-through-eighteen-sharp-prime-budgets.md), let k(m,d) be the fewest primes for m matched pairs when every forbidden directed cross-pair needs d distinct witnesses. Equivalently choose m binary rows with at least d coordinates of each ordered difference. The exact budgets are
```
k(19,1)=k(20,1)=6,       k(19,2)=k(20,2)=10.
For d≥3:
 k(19,d) = ceil(19d/5)
 k(20,d) = ceil(19d/5) + [d ≡ 5 mod 10].
```
This is an optimum within the compiler, not for arbitrary Gilbreath wheel configurations.

## General lower bounds and repeating banks

Sperner gives the one-witness case: width five supports at most ten incomparable rows, while all twenty weight-three rows on six coordinates work. A cut column witnesses at most 90 ordered pairs for m=19, and 100 for m=20. Counting d·m(m−1) gives the common ceiling. At m=20 and d≡5 mod 10 the ceiling is an odd integer and would have to attain the cut bound exactly. Every cut would then be balanced, and every pair would have exactly d witnesses in each direction. Hence all row weights would agree, but balance would give that common weight as half the odd length. One extra column is necessary.

For d=3,4 use balanced rows and their negatives from Hadamard orders 12,16. For d=5 use the normalized order-20 matrix: delete its first (constant) row and column for m=19, and use balanced rows and their negatives with all columns for m=20. For d=6,7 use translates of the nonzero squares over fields of sizes 23 and 27. For d=8,9 use normalized Hadamard orders 32 and 36 with first row and column deleted. Order 36 is the Paley-II block from the symmetric order-18 conference matrix. For d=10 retain all twenty order-20 rows, delete the constant column and double each remaining column with its complement; this is length 38 with ten witnesses in each direction. For d=11,12 take the QR banks at 43 and 47, select twenty rows agreeing at one column and delete that column. Thus d=3,…,12 is covered. Repeating the d=10 bank preserves the ceiling and the exceptional congruence exactly. The finite code verifies every named direction, including the extension field of size 27.

## Why two witnesses need ten columns

On nine bits, weights at most one or at least eight are impossible with multiple rows. If a row has weight two, all other rows avoid its support; their seven remaining coordinates have Hamming distance at least four, so there are at most eight other rows by the sum-of-distances bound. If a row has weight three, every other row meets its support in zero or one position. This gives four groups, each a Hamming-distance-four code on six coordinates, hence gives at most four rows per group by the same bound. Complements handle weights six and seven. So only weights four and five could yield nineteen rows.

For weight four alone, through each coordinate the remaining triples pairwise meet in at most one point. In each such triple family on eight points a point lies in at most three triples, since their residual pairs must be disjoint. There are at most eight triples, and summing over nine coordinates gives at most eighteen original rows. Complement for weight five alone.

For mixed weights, fix a weight-four set to mask 15. A weight-five set has intersection zero, one or two with it; permuting the nine positions gives anchors 496, 241 or 115. The exact search on the remaining compatibility graph rejects a nineteen-clique in all three cases. The greedy coloring in the replay creates independent color classes, bounding each still-eligible prefix by its number of colors; this is a rigorous branch bound, not a sampling test. Shorter banks pad to nine with zero columns. Twenty explicit weight-five rows of length ten meet both directed differences, as checked below.

```js
const W=new Uint8Array(512);
for(let x=1;x<512;x++)W[x]=W[x>>1]+(x&1);
const good=(x,y)=>W[x&~y]>=2&&W[y&~x]>=2;
function max(first,target){
 const V=Array.from({length:512},(_,i)=>i).filter(i=>(W[i]===4||W[i]===5)&&first.every(x=>good(i,x)));
 const bit=V.map((_,i)=>1n<<BigInt(i)),id=new Map(bit.map((x,i)=>[x,i]));
 const G=V.map((x,i)=>V.reduce((v,y,j)=>i!==j&&good(x,y)?v|bit[j]:v,0n));
 let nodes=0,ans=null;
 function go(P,R){
  nodes++;
  let A=P, ord=[],col=[],c=0;
  while(A){c++;let B=A;while(B){const l=B&-B,j=id.get(l);ord.push(j);col.push(c);A^=l;B&=~(l|G[j]);}}
  for(let i=ord.length-1;i>=0;i--){
   if(R.length+col[i]<target)return false;
   const j=ord[i],n=P&G[j];R.push(V[j]);
   if(R.length===target){ans=R.slice();return true;}
   if(n&&go(n,R))return true;
   R.pop();P^=bit[j];
  }
  return false;
 }
 go((1n<<BigInt(V.length))-1n,first.slice());
 if(ans!==null)throw Error(ans);return [V.length,nodes];
}

const sizes=[496,241,115].map(b=>max([15,b],19));
if(JSON.stringify(sizes)!=='[[120,1873],[120,44],[132,168]]')throw Error(sizes);
function qr(q){
 function plus(a,b){if(q!==27)return (a+b)%q;let z=0,u=1;for(let i=0;i<3;i++,a=Math.floor(a/3),b=Math.floor(b/3),u*=3)z+=(a%3+b%3)%3*u;return z;}
 function sq(a){
  if(q!==27)return a*a%q;
  const d=[a%3,Math.floor(a/3)%3,Math.floor(a/9)],c=Array(5).fill(0);
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]+=d[i]*d[j];
  for(let i=4;i>=3;i--){c[i-2]+=c[i];c[i-3]-=c[i];}
  return c.slice(0,3).reduce((v,x,i)=>v+((x%3+3)%3)*3**i,0);
 }
 const Z=new Set(Array.from({length:q-1},(_,i)=>sq(i+1)));
 return Array.from({length:q},(_,s)=>Array.from({length:q},(_,j)=>Number(Z.has(plus(s,j)))));
}
function normalize(H){return H.map((r,i)=>r.map((x,j)=>x*H[0][j]*H[i][0]*H[0][0]));}
function conference(q){
 const S=new Set(Array.from({length:q-1},(_,i)=>(i+1)**2%q));
 return Array.from({length:q+1},(_,i)=>Array.from({length:q+1},(_,j)=>
 i===j?0:i===0?1:j===0?(q%4===1?1:-1):S.has((i-j+q)%q)?1:-1));
}
function hadI(q){return normalize(conference(q).map((r,i)=>r.map((v,j)=>i===j?1:v)));}
function hadII(q){
 const C=conference(q),n=q+1;
 return normalize(Array.from({length:2*n},(_,i)=>Array.from({length:2*n},(_,j)=>{
  const v=C[i%n][j%n],u=Number(i%n===j%n);
  return i<n?(j<n?v+u:v-u):(j<n?v-u:-v-u);
 })));
}
function walsh(n){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>W[i&j]%2?-1:1));}
const binary=H=>H.map(r=>r.map(x=>Number(x===1)));
const cut=H=>binary(H.slice(1).map(r=>r.slice(1)));
const balanced=H=>binary(H.slice(1).flatMap(r=>[r,r.map(v=>-v)]));
const drop=H=>H.filter(r=>!r[0]).map(r=>r.slice(1));
function verify(R,m,d,len){
 R=R.slice(0,m);
 if(R.length!==m||R.some(r=>r.length!==len))throw Error('size '+[m,d,len]);
 for(let i=0;i<m;i++)for(let j=0;j<m;j++)if(i!==j&&R[i].reduce((s,x,k)=>s+(x&&!R[j][k]),0)<d)throw Error('pair '+[m,d,i,j]);
}
const small=[242,662,426,838,789,976,527,286,809,91,233,618,453,369,61,716,696,563,403,295];
const H20=hadI(19),repeat=binary(H20.map(r=>r.slice(1).flatMap(v=>[v,-v])));
for(const m of [19,20]){
 const bank={2:small.map(v=>Array.from({length:10},(_,i)=>(v>>i)&1)),
 3:balanced(hadI(11)),4:balanced(walsh(16)),5:m===19?cut(H20):balanced(H20),
 6:qr(23),7:qr(27),8:cut(walsh(32)),9:cut(hadII(17)),10:repeat,11:drop(qr(43)),12:drop(qr(47))};
 for(let d=2;d<=12;d++)verify(bank[d],m,d,d===2?10:Math.ceil(19*d/5)+Number(m===20&&d%10===5));
}
```
